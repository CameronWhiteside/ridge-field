//! Settled ridge polylines -> smooth SVG path strings. Ridges are mapped from
//! the unit domain onto the given view and smoothed with a Catmull-Rom spline
//! (rendered as cubic Béziers) so the ink reads as flowing ridge lines, not
//! faceted polylines. Ported from `svg.ts`.

use crate::extract::Ridge;
use crate::vec2::Vec2;

/// A pixel-space view rectangle that unit-domain ridge points are mapped
/// into: `x' = p.x * width`, `y' = p.y * height`.
#[derive(Copy, Clone, Debug)]
pub struct SvgView {
    /// View width in pixels.
    pub width: f32,
    /// View height in pixels.
    pub height: f32,
}

fn map_point(p: Vec2, view: SvgView) -> Vec2 {
    Vec2::new(p.x * view.width, p.y * view.height)
}

fn fmt(n: f32) -> String {
    format!("{n:.2}")
}

/// Catmull-Rom spline through `pts` as an SVG path. Open by default; `closed`
/// wraps the spline into a loop. Falls back to a polyline for < 3 points.
/// Returns an empty string for fewer than 2 points.
fn spline_path(pts: &[Vec2], closed: bool) -> String {
    if pts.len() < 2 {
        return String::new();
    }
    if pts.len() == 2 {
        return format!(
            "M{},{} L{},{}",
            fmt(pts[0].x),
            fmt(pts[0].y),
            fmt(pts[1].x),
            fmt(pts[1].y)
        );
    }
    let at = |i: isize| -> Vec2 {
        if closed {
            let n = pts.len() as isize;
            pts[i.rem_euclid(n) as usize]
        } else {
            let idx = i.max(0).min(pts.len() as isize - 1);
            pts[idx as usize]
        }
    };
    let last = if closed {
        pts.len() as isize
    } else {
        pts.len() as isize - 1
    };
    let mut d = format!("M{},{}", fmt(pts[0].x), fmt(pts[0].y));
    for i in 0..last {
        let p0 = at(i - 1);
        let p1 = at(i);
        let p2 = at(i + 1);
        let p3 = at(i + 2);
        let c1x = p1.x + (p2.x - p0.x) / 6.0;
        let c1y = p1.y + (p2.y - p0.y) / 6.0;
        let c2x = p2.x - (p3.x - p1.x) / 6.0;
        let c2y = p2.y - (p3.y - p1.y) / 6.0;
        d.push_str(&format!(
            " C{},{} {},{} {},{}",
            fmt(c1x),
            fmt(c1y),
            fmt(c2x),
            fmt(c2y),
            fmt(p2.x),
            fmt(p2.y)
        ));
    }
    if closed {
        d.push_str(" Z");
    }
    d
}

/// Emit smooth SVG `d` strings for the given ridges in the given view.
/// Ridges with fewer than 2 points are skipped.
pub fn to_svg_paths(ridges: &[Ridge], view: SvgView) -> Vec<String> {
    let mut paths = Vec::new();
    for ridge in ridges {
        if ridge.points.len() < 2 {
            continue;
        }
        let mapped: Vec<Vec2> = ridge.points.iter().map(|p| map_point(*p, view)).collect();
        let d = spline_path(&mapped, ridge.closed);
        if !d.is_empty() {
            paths.push(d);
        }
    }
    paths
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::extract::Ridge;
    use crate::vec2::Vec2;

    #[test]
    fn emits_valid_path_strings() {
        let ridges = vec![Ridge {
            points: vec![
                Vec2::new(0.2, 0.2),
                Vec2::new(0.4, 0.3),
                Vec2::new(0.6, 0.25),
                Vec2::new(0.8, 0.4),
            ],
            closed: false,
        }];
        let paths = to_svg_paths(
            &ridges,
            SvgView {
                width: 200.0,
                height: 200.0,
            },
        );
        assert_eq!(paths.len(), 1);
        assert!(paths[0].starts_with('M'));
        assert!(paths[0].contains('C'));
    }

    #[test]
    fn skips_degenerate_ridges() {
        let ridges = vec![Ridge {
            points: vec![Vec2::new(0.5, 0.5)],
            closed: false,
        }];
        let paths = to_svg_paths(
            &ridges,
            SvgView {
                width: 200.0,
                height: 200.0,
            },
        );
        assert!(paths.is_empty());
    }
}
