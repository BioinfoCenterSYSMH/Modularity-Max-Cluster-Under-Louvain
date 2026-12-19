#ifndef MML_BRANCH_POOL_H
#define MML_BRANCH_POOL_H

#include "interval_threads.h"
#include "engineering_observer.h"
#include <deque>
#include <functional>

namespace mml_branch_pool {
using Clock = std::chrono::steady_clock;
inline double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }

struct Stats {
    double wall = 0;
    std::vector<double> busy, roots, branches, prefix_received;
    explicit Stats(int workers = 0) : busy(workers), roots(workers), branches(workers), prefix_received(workers) {}
};

class Pool;
inline thread_local Pool* current = nullptr;
inline thread_local std::size_t worker_id = 0;

// Each initial interval owns its structural scan. While it awaits donated
// children, its worker can run independent branch jobs for any interval.
// Branch jobs never wait on descendants. No nested pools or extra workers.
class Pool {
    std::mutex mutex;
    std::condition_variable cv;
    std::size_t next_root = 0, roots_done = 0, waiting = 0, finished = 0;
    std::deque<std::function<void()>> ready;
    std::atomic<bool> want_work{false}, cancel{false};
    std::exception_ptr error;
    std::vector<double> idle;
    Stats& stats;

    void update_demand() { want_work.store(waiting > ready.size(), std::memory_order_relaxed); }

    template<class Predicate>
    void wait_idle(std::unique_lock<std::mutex>& lock, Predicate available) {
        ++waiting;
        update_demand();
        mml_eng::pool_state(waiting,ready.size());
        mml_eng::Stage waiting_phase(mml_eng::pool_wait);
        const auto start = Clock::now();
        cv.wait(lock, available);
        idle[worker_id] += seconds(Clock::now() - start);
        --waiting;
        update_demand();
    }

    void take_branch(std::unique_lock<std::mutex>& lock) {
        auto job = std::move(ready.front());
        ready.pop_front();
        update_demand();
        lock.unlock();
        ++stats.branches[worker_id];
        mml_eng::add(mml_eng::branches_received);
        job();
        lock.lock();
    }

public:
    const bool prefix_donation;
    explicit Pool(Stats& out) : idle(out.busy.size()), stats(out), prefix_donation([] {
        const char* v = std::getenv("MML_PREFIX_DONATION");
        return !(v && v[0]=='0' && !v[1]);
    }()) {}
    void received_prefix() { ++stats.prefix_received[worker_id]; }
    std::size_t size() const { return idle.size(); }
    bool wants_work() const { return want_work.load(std::memory_order_relaxed); }

    // Build/move a snapshot only after reserving an actual waiting worker.
    // Queued donated snapshots are therefore bounded by the pool size.
    template<class Make>
    bool offer(Make make) {
        if (!wants_work()) return false;
        std::lock_guard<std::mutex> lock(mutex);
        if (cancel.load() || waiting <= ready.size()) return false;
        ready.emplace_back(make());
        mml_eng::add(mml_eng::donations_accepted);
        mml_eng::pool_state(waiting,ready.size());
        update_demand();
        cv.notify_all();
        return true;
    }

    void complete(std::atomic<std::size_t>& outstanding) {
        if (outstanding.fetch_sub(1) == 1) {
            std::lock_guard<std::mutex> lock(mutex);
            cv.notify_all();
        }
    }

    void join_group(const std::atomic<std::size_t>& outstanding) {
        std::unique_lock<std::mutex> lock(mutex);
        while (outstanding.load() && !cancel.load()) {
            if (!ready.empty()) take_branch(lock);
            else wait_idle(lock, [&] { return !ready.empty() || !outstanding.load() || cancel.load(); });
        }
        if (cancel.load()) throw std::runtime_error("Branch enumeration cancelled");
    }

    template<class Evaluate>
    void run(std::size_t count, Evaluate evaluate) {
        auto* main_recorder=mml_eng::current;
        mml_eng::Stage control_phase(mml_eng::pool_control);
        auto* session_meter=mml_budget::active;
    auto work = [&](std::size_t id) {
            mml_eng::Recorder worker_recorder(main_recorder,static_cast<int>(id));
            mml_eng::set_phase(mml_eng::pool_control);
            current = this;
            worker_id = id;
            mml_budget::Scope budget_scope(session_meter);
        interval_threads::cancel_flag = &cancel;
            const auto start = Clock::now();
            try {
                std::unique_lock<std::mutex> lock(mutex);
                while (!cancel.load() && roots_done < count) {
                    if (next_root < count) {
                        const auto idx = next_root++;
                        lock.unlock();
                        ++stats.roots[id];
                        evaluate(idx);
                        lock.lock();
                        ++roots_done;
                        if (roots_done == count) cv.notify_all();
                    } else if (!ready.empty()) take_branch(lock);
                    else wait_idle(lock, [&] { return !ready.empty() || roots_done == count || cancel.load(); });
                }
            } catch (...) {
                std::lock_guard<std::mutex> lock(mutex);
                mml_eng::add(mml_eng::failed_worker);
                if (mml_eng::current) {
                    try { throw; } catch (const std::bad_alloc&) { mml_eng::add(mml_eng::worker_bad_alloc); }
                    catch (...) {}
                }
                if (!error) error = std::current_exception();
                cancel.store(true);
                cv.notify_all();
            }
            stats.busy[id] = seconds(Clock::now() - start) - idle[id];
            interval_threads::cancel_flag = nullptr;
            current = nullptr;
            std::lock_guard<std::mutex> lock(mutex);
            ++finished;
            cv.notify_all();
        };
        std::exception_ptr caller_error;
        std::vector<std::thread> threads;
        threads.reserve(size());
        const auto start = Clock::now();
        try {
            for (std::size_t id = 0; id < size(); ++id) threads.emplace_back(work, id);
            std::unique_lock<std::mutex> lock(mutex);
            while (finished < size()) {
                if (cv.wait_for(lock, std::chrono::milliseconds(100), [&] { return finished == size(); })) break;
                lock.unlock();
                Rcpp::checkUserInterrupt();
                lock.lock();
            }
        } catch (...) {
            caller_error = std::current_exception();
            std::lock_guard<std::mutex> lock(mutex);
            cancel.store(true);
            cv.notify_all();
        }
        for (auto& thread : threads) thread.join();
        stats.wall = seconds(Clock::now() - start);
        if (caller_error) std::rethrow_exception(caller_error);
        if (error) std::rethrow_exception(error);
    }
};
} // namespace mml_branch_pool
#endif
