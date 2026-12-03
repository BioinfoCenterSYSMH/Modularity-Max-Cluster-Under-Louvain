    auto bound = edge_cluster_bound(graph, total, cap);
    mml_eng::position(0,0);
    mml_eng::set_phase(mml_eng::plan);
    StructuralPlan plan(graph, total);
    const bool impossible = cap && plan.component_count() > static_cast<std::size_t>(cap);
    if (impossible) {
        // Cells from different connected components never share a group.
        bound = Rational(0);
    } else if (cap) {
        const Rational& singleton_tail = plan.singleton_tail();
        if (!bound || singleton_tail < *bound) bound = singleton_tail;
    }
    const bool cut = bound && (!requested || *bound <= *requested);
    const auto limit = cut ? bound : requested;
    const bool include_upper = !cut && requested.has_value();
    mml_eng::set_phase(mml_eng::initial_ranges);
    t_planned=Clock::now();
    const auto initial = initial_ranges(plan, split_points, limit, workers, impossible);
    const auto starts = initial.starts();
    const int used = impossible ? 0 : simple_workers(plan, starts, limit, workers);
    mml_branch_pool::Stats stats(used);
    used_workers=used;
    cuts=initial.cut_text();
    t_enumerate=Clock::now();
    IntervalData path;
    if (impossible) mml_progress::begin(0);
    if (!impossible) path = scan_parallel(plan, starts, limit, include_upper, cap, stats);
    result_path=std::move(path);
    plan.release_scan_storage();
