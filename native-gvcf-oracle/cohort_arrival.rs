// Independent start-key heap simulation of pinned HTSJDK iterator ordering.
// Equal insertions stay below parents; removal chooses left child on equal keys.
pub fn cohort_arrival(starts: &[Vec<u32>], input_order: &[usize]) -> Vec<(usize, usize)> {
    fn offer(heap: &mut Vec<(u32, usize, usize)>, item: (u32, usize, usize)) {
        heap.push(item);
        let mut i = heap.len() - 1;
        while i > 0 {
            let parent = (i - 1) / 2;
            if heap[parent].0 <= heap[i].0 {
                break;
            }
            heap.swap(parent, i);
            i = parent;
        }
    }
    let mut heap = Vec::new();
    for &t in input_order {
        offer(&mut heap, (starts[t][0], t, 0));
    }
    let mut result = Vec::new();
    while !heap.is_empty() {
        let (_, t, r) = heap.swap_remove(0);
        let mut i = 0;
        while 2 * i + 1 < heap.len() {
            let mut child = 2 * i + 1;
            if child + 1 < heap.len() && heap[child + 1].0 < heap[child].0 {
                child += 1;
            }
            if heap[i].0 <= heap[child].0 {
                break;
            }
            heap.swap(i, child);
            i = child;
        }
        result.push((t, r));
        if r + 1 < starts[t].len() {
            offer(&mut heap, (starts[t][r + 1], t, r + 1));
        }
    }
    result
}
