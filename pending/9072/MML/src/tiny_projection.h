#ifndef MML_TINY_PROJECTION_H
#define MML_TINY_PROJECTION_H
// Call after every active block has certified its complete result. Entries
// below zero are unchanged isolates. Original cell order supplies native IDs.
inline void tiny_project(std::vector<int>& labels, const std::vector<int>& representative) {
    std::vector<int> assigned(representative.size(),-1);
    int next = 0;
    for (int& label : labels) {
        const int merged = representative[label];
        int& id = assigned[merged < 0 ? label : merged];
        if (id < 0) id = next++;
        label = id;
    }
}
#endif
