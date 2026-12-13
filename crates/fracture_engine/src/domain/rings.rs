//! Node-sharing topological ring expansion (`diexp4.f`: Type 4 and Types 1–3).

use std::collections::{BTreeMap, BTreeSet};

use crate::frame::front::CrackFront;
use crate::snapshot::context::FractureContext;

/// Station ring-expansion kind matching WARP3D `domain_type` 1–4.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StationKind {
    UniformType4,
    PointwiseType1,
    PointwiseType2,
    PointwiseType3,
}

/// Element and node-sheet membership for a single ring `1..=max_ring`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingPlan {
    pub ring: usize,
    /// Sorted cumulative element labels in Rings `1..=ring`.
    pub elements: Vec<u32>,
    /// Nodes on the peak sheet (`q = 1.0`).
    pub peak_nodes: BTreeSet<u32>,
    /// Nodes on the adjacent bounding zero sheet(s) (`q = 0.0`).
    pub zero_sheet_nodes: BTreeSet<u32>,
}

/// Expand `Ring 1..=max_ring` for Type 4 uniform front advance (`diexp4.f::diexp4`),
/// plus the exterior `max_ring + 1` halo element set.
pub fn expand_uniform_rings(
    node_to_elems: &BTreeMap<u32, Vec<u32>>,
    ctx: &FractureContext,
    front: &CrackFront,
    max_ring: usize,
) -> (Vec<RingPlan>, BTreeSet<u32>) {
    let mut active_nodes = front.all_front_nodes.clone();
    let mut cumulative_elems = BTreeSet::new();
    let mut plans = Vec::with_capacity(max_ring);

    for ring in 1..=max_ring + 1 {
        let mut next_nodes = BTreeSet::new();
        for &node in &active_nodes {
            if let Some(elems) = node_to_elems.get(&node) {
                for &el in elems {
                    cumulative_elems.insert(el);
                }
            }
        }
        if ring <= max_ring {
            plans.push(RingPlan {
                ring,
                elements: cumulative_elems.iter().copied().collect(),
                peak_nodes: active_nodes.clone(),
                zero_sheet_nodes: BTreeSet::new(),
            });
            for &el in &cumulative_elems {
                if let Some(entry) = ctx.elements.get(&el) {
                    for &n in &entry.nodes {
                        next_nodes.insert(n);
                    }
                }
            }
            active_nodes = next_nodes;
        }
    }

    (plans, cumulative_elems)
}

/// Expand `Ring 1..=max_ring` for pointwise station `k` (`diexp4.f::diexp13`),
/// plus the exterior `max_ring + 1` halo element set.
#[allow(clippy::too_many_arguments)]
pub fn expand_pointwise_rings(
    node_to_elems: &BTreeMap<u32, Vec<u32>>,
    ctx: &FractureContext,
    front: &CrackFront,
    kind: StationKind,
    left_front_idx: Option<usize>,
    peak_front_idx: usize,
    right_front_idx: Option<usize>,
    max_ring: usize,
) -> (Vec<RingPlan>, BTreeSet<u32>) {
    let Some((mut sheets, peak_idx)) = initial_pointwise_sheets(
        front,
        kind,
        left_front_idx,
        peak_front_idx,
        right_front_idx,
    ) else {
        return expand_uniform_rings(node_to_elems, ctx, front, max_ring);
    };

    let mut ring_elems = BTreeSet::new();
    let mut plans = Vec::with_capacity(max_ring);

    for ring in 1..=max_ring {
        if ring > 1 {
            expand_sheets_by_edge_walk(ctx, &mut sheets, &ring_elems);
        }
        accumulate_peak_elements(node_to_elems, &sheets[peak_idx], &mut ring_elems);
        plans.push(RingPlan {
            ring,
            elements: ring_elems.iter().copied().collect(),
            peak_nodes: sheets[peak_idx].clone(),
            zero_sheet_nodes: zero_sheet_nodes_for(&sheets, peak_idx),
        });
    }

    (plans, halo_elements_for_rings(ctx, node_to_elems, &ring_elems))
}

fn insert_front_cluster(
    sheets: &mut [BTreeSet<u32>; 3],
    sheet_idx: usize,
    front: &CrackFront,
    front_idx: usize,
) {
    for &n in &front.coincident_nodes[front_idx] {
        sheets[sheet_idx].insert(n);
    }
}

/// Returns `None` for `UniformType4` (caller delegates to [`expand_uniform_rings`]).
fn initial_pointwise_sheets(
    front: &CrackFront,
    kind: StationKind,
    left_front_idx: Option<usize>,
    peak_front_idx: usize,
    right_front_idx: Option<usize>,
) -> Option<([BTreeSet<u32>; 3], usize)> {
    let mut sheets: [BTreeSet<u32>; 3] = [BTreeSet::new(), BTreeSet::new(), BTreeSet::new()];
    let peak_idx = match kind {
        StationKind::PointwiseType1 => {
            insert_front_cluster(&mut sheets, 0, front, peak_front_idx);
            if let Some(r) = right_front_idx {
                insert_front_cluster(&mut sheets, 1, front, r);
            }
            0
        }
        StationKind::PointwiseType2 => {
            if let Some(l) = left_front_idx {
                insert_front_cluster(&mut sheets, 0, front, l);
            }
            insert_front_cluster(&mut sheets, 1, front, peak_front_idx);
            if let Some(r) = right_front_idx {
                insert_front_cluster(&mut sheets, 2, front, r);
            }
            1
        }
        StationKind::PointwiseType3 => {
            if let Some(l) = left_front_idx {
                insert_front_cluster(&mut sheets, 1, front, l);
            }
            insert_front_cluster(&mut sheets, 2, front, peak_front_idx);
            2
        }
        StationKind::UniformType4 => return None,
    };
    Some((sheets, peak_idx))
}

fn expand_sheets_by_edge_walk(
    ctx: &FractureContext,
    sheets: &mut [BTreeSet<u32>; 3],
    ring_elems: &BTreeSet<u32>,
) {
    let mut new_sheets = sheets.clone();
    for &el in ring_elems {
        let Some(entry) = ctx.elements.get(&el) else {
            continue;
        };
        for edge in entry.kind.edges() {
            let c1 = entry.nodes[edge[0]];
            let c2 = entry.nodes[edge[1]];
            let m1 = find_sheet(sheets, c1);
            let m2 = find_sheet(sheets, c2);
            match (m1, m2) {
                (Some(s1), None) => {
                    new_sheets[s1].insert(c2);
                }
                (None, Some(s2)) => {
                    new_sheets[s2].insert(c1);
                }
                _ => {}
            }
        }
    }
    *sheets = new_sheets;
}

fn accumulate_peak_elements(
    node_to_elems: &BTreeMap<u32, Vec<u32>>,
    peak_sheet: &BTreeSet<u32>,
    ring_elems: &mut BTreeSet<u32>,
) {
    for &n in peak_sheet {
        if let Some(elems) = node_to_elems.get(&n) {
            for &el in elems {
                ring_elems.insert(el);
            }
        }
    }
}

fn zero_sheet_nodes_for(sheets: &[BTreeSet<u32>; 3], peak_idx: usize) -> BTreeSet<u32> {
    let mut zero_sheet_nodes = BTreeSet::new();
    for (idx, sheet) in sheets.iter().enumerate() {
        if idx != peak_idx {
            for &n in sheet {
                zero_sheet_nodes.insert(n);
            }
        }
    }
    zero_sheet_nodes
}

fn halo_elements_for_rings(
    ctx: &FractureContext,
    node_to_elems: &BTreeMap<u32, Vec<u32>>,
    ring_elems: &BTreeSet<u32>,
) -> BTreeSet<u32> {
    // Ring max_ring + 1 exterior halo for nodal extrapolation
    let mut halo_elems = ring_elems.clone();
    for &el in ring_elems {
        if let Some(entry) = ctx.elements.get(&el) {
            for &n in &entry.nodes {
                if let Some(adj) = node_to_elems.get(&n) {
                    for &ael in adj {
                        halo_elems.insert(ael);
                    }
                }
            }
        }
    }
    halo_elems
}

fn find_sheet(sheets: &[BTreeSet<u32>; 3], node: u32) -> Option<usize> {
    (0..3).find(|&idx| sheets[idx].contains(&node))
}
