//! Bounding boxes and a bounding volume hierarchy over them.

use nalgebra::Vector3;

/// Axis-aligned box in the spatial coordinates of a chart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aabb {
    pub min: Vector3<f64>,
    pub max: Vector3<f64>,
}

impl Aabb {
    pub fn around(points: &[Vector3<f64>]) -> Aabb {
        let mut bounds = Aabb {
            min: points[0],
            max: points[0],
        };
        for p in &points[1..] {
            bounds.min = bounds.min.inf(p);
            bounds.max = bounds.max.sup(p);
        }
        bounds
    }

    /// False if either box has a NaN bound: a curve that could not be transitioned hits nothing.
    pub fn overlaps(&self, other: &Aabb) -> bool {
        (0..3).all(|i| self.min[i] <= other.max[i] && other.min[i] <= self.max[i])
    }

    pub fn expanded(&self, margin: f64) -> Aabb {
        let margin = Vector3::repeat(margin);
        Aabb {
            min: self.min - margin,
            max: self.max + margin,
        }
    }

    /// The box moved by `by` along `axis`.
    pub fn shifted(&self, axis: usize, by: f64) -> Aabb {
        let mut shifted = *self;
        shifted.min[axis] += by;
        shifted.max[axis] += by;
        shifted
    }

    /// The smallest box containing both.
    pub fn union(&self, other: &Aabb) -> Aabb {
        Aabb {
            min: self.min.inf(&other.min),
            max: self.max.sup(&other.max),
        }
    }
}

/// Leaves hold at most this many boxes.
const LEAF_SIZE: usize = 4;

/// Bounding volume hierarchy over a fixed set of boxes: a binary tree whose nodes bound their
/// children, split at the median of the box centres along the widest axis. Built once; a query
/// visits exactly the boxes that overlap the query box.
pub struct Bvh {
    boxes: Vec<Aabb>,
    nodes: Vec<Node>,
    /// Box indices, each leaf owning a contiguous range.
    order: Vec<usize>,
}

struct Node {
    bounds: Aabb,
    /// Leaf: range in `order`. Inner node: `start` is the index of the second child; the first
    /// child follows the node directly.
    start: usize,
    count: usize,
}

impl Bvh {
    pub fn new(boxes: &[Aabb]) -> Bvh {
        let mut bvh = Bvh {
            boxes: boxes.to_vec(),
            nodes: Vec::with_capacity(2 * boxes.len()),
            order: (0..boxes.len()).collect(),
        };
        if !boxes.is_empty() {
            bvh.build(boxes, 0, boxes.len());
        }
        bvh
    }

    fn build(&mut self, boxes: &[Aabb], start: usize, end: usize) {
        let range = &mut self.order[start..end];
        let bounds = range
            .iter()
            .skip(1)
            .fold(boxes[range[0]], |b, &i| b.union(&boxes[i]));
        let node = self.nodes.len();
        self.nodes.push(Node {
            bounds,
            start,
            count: end - start,
        });
        if end - start <= LEAF_SIZE {
            return;
        }
        let centre = |i: usize| (boxes[i].min + boxes[i].max) / 2.0;
        let centres = Aabb::around(&range.iter().map(|&i| centre(i)).collect::<Vec<_>>());
        let axis = (centres.max - centres.min).imax();
        let middle = (end - start) / 2;
        range.select_nth_unstable_by(middle, |&a, &b| centre(a)[axis].total_cmp(&centre(b)[axis]));
        self.build(boxes, start, start + middle);
        let second = self.nodes.len();
        self.build(boxes, start + middle, end);
        self.nodes[node].start = second;
        self.nodes[node].count = 0;
    }

    /// Call `visit` with the index of every box that overlaps `query`.
    pub fn query(&self, query: &Aabb, mut visit: impl FnMut(usize)) {
        if self.nodes.is_empty() {
            return;
        }
        // The tree is balanced, so its depth stays far below the stack's size.
        let mut stack = [0usize; 64];
        let mut depth = 1;
        while depth > 0 {
            depth -= 1;
            let index = stack[depth];
            let node = &self.nodes[index];
            if !node.bounds.overlaps(query) {
                continue;
            }
            if node.count > 0 {
                for &i in &self.order[node.start..node.start + node.count] {
                    if self.boxes[i].overlaps(query) {
                        visit(i);
                    }
                }
            } else {
                stack[depth] = node.start;
                stack[depth + 1] = index + 1;
                depth += 2;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Small deterministic generator (SplitMix64) for random boxes.
    fn uniform(state: &mut u64) -> f64 {
        *state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        (z ^ (z >> 31)) as f64 / u64::MAX as f64
    }

    fn random_box(state: &mut u64, extent: f64, size: f64) -> Aabb {
        let mut point = || {
            Vector3::new(
                extent * (2.0 * uniform(state) - 1.0),
                extent * (2.0 * uniform(state) - 1.0),
                extent * (2.0 * uniform(state) - 1.0),
            )
        };
        let (a, b) = (point(), point());
        let corner = a;
        Aabb::around(&[corner, corner + (b / extent) * size])
    }

    /// A query visits exactly the boxes that overlap it, each once.
    #[test]
    fn queries_visit_exactly_the_overlapping_boxes() {
        let mut state = 99;
        for count in [0, 1, 3, 4, 5, 17, 100, 1000] {
            let boxes: Vec<Aabb> = (0..count)
                .map(|_| random_box(&mut state, 10.0, 1.0))
                .collect();
            let bvh = Bvh::new(&boxes);
            for _ in 0..200 {
                let query = random_box(&mut state, 10.0, 3.0);
                let mut visited = Vec::new();
                bvh.query(&query, |i| visited.push(i));
                visited.sort();
                let expected: Vec<usize> =
                    (0..count).filter(|&i| boxes[i].overlaps(&query)).collect();
                assert_eq!(visited, expected);
            }
        }
    }
}
