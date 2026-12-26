//! Connected groups of indexed items: a disjoint-set forest.

/// Connected groups of items by index. The representative of a group is
/// its smallest index, whatever the order of the joins.
#[derive(Default)]
pub(crate) struct Groups(Vec<usize>);

impl Groups {
    /// `count` items, `0..count`, each a group of its own.
    pub(crate) fn with_count(count: usize) -> Self {
        let mut groups = Self::default();
        groups.allocate(count);
        groups
    }

    /// Adds `count` items after the existing ones, each a group of its
    /// own, and returns the index of the first.
    pub(crate) fn allocate(&mut self, count: usize) -> usize {
        let start = self.0.len();
        self.0.extend(start..start + count);
        start
    }

    /// The number of items.
    pub(crate) fn len(&self) -> usize {
        self.0.len()
    }

    /// The representative of the group of `node`.
    pub(crate) fn root(&mut self, mut node: usize) -> usize {
        while self.0[node] != node {
            self.0[node] = self.0[self.0[node]];
            node = self.0[node];
        }
        node
    }

    /// Joins the groups of `a` and `b`.
    pub(crate) fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        if a != b {
            self.0[a.max(b)] = a.min(b);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_smallest_index_of_a_group_represents_it_whatever_the_order_of_the_joins() {
        let mut groups = Groups::default();
        assert_eq!(groups.allocate(3), 0);
        assert_eq!(groups.allocate(3), 3);
        for other in [3, 4, 5] {
            groups.join(2, other);
        }
        groups.join(5, 0);
        assert_eq!(
            (0..6).map(|node| groups.root(node)).collect::<Vec<_>>(),
            [0, 1, 0, 0, 0, 0]
        );
        assert_eq!(groups.len(), 6);
    }

    #[test]
    fn every_item_starts_as_its_own_group() {
        let mut groups = Groups::with_count(3);
        assert_eq!(
            (0..3).map(|node| groups.root(node)).collect::<Vec<_>>(),
            [0, 1, 2]
        );
        assert_eq!(groups.len(), 3);
    }
}
