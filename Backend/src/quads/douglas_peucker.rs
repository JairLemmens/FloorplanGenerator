//! Douglas-Peucker polyline simplification (iterative, first and last point always kept).

/// Which points of `points` ([x, y]) Douglas-Peucker keeps at tolerance `epsilon`.
pub fn dp_keep(points: &[[f64; 2]], epsilon: f64) -> Vec<bool> {
    let len = points.len();
    if len <= 2 || epsilon <= 0.0 {
        return vec![true; len];
    }
    let eps_sq = epsilon * epsilon;
    let mut keep = vec![false; len];
    keep[0] = true;
    keep[len - 1] = true;
    let mut stack = vec![(0usize, len - 1)];
    while let Some((s, e)) = stack.pop() {
        if e <= s + 1 {
            continue;
        }
        let (a, b) = (points[s], points[e]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let denom = dx * dx + dy * dy;
        let mut best = (0.0, 0usize);
        for i in (s + 1)..e {
            let (px, py) = (points[i][0] - a[0], points[i][1] - a[1]);
            let d = if denom == 0.0 {
                px * px + py * py
            } else {
                let c = dy * px - dx * py;
                c * c / denom
            };
            if d > best.0 {
                best = (d, i);
            }
        }
        if best.0 > eps_sq {
            keep[best.1] = true;
            stack.push((s, best.1));
            stack.push((best.1, e));
        }
    }
    keep
}

/// Simplified copy of `points`.
pub fn douglas_peucker(points: &[[f64; 2]], epsilon: f64) -> Vec<[f64; 2]> {
    dp_keep(points, epsilon)
        .into_iter()
        .zip(points)
        .filter_map(|(k, &p)| k.then_some(p))
        .collect()
}
