//! Tetrahedral stereo parities from 2D/3D coordinates and wedge bonds.

/// Sign of the signed volume of four neighbour positions given in canonical-number order
/// (lowest first): `+1`, `-1`, or `0` when degenerate.
pub fn volume_sign(p: [[f64; 3]; 4]) -> i32 {
    let d = |a: usize| [p[a][0] - p[3][0], p[a][1] - p[3][1], p[a][2] - p[3][2]];
    let (a, b, c) = (d(0), d(1), d(2));
    let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
    if det > 1e-6 {
        1
    } else if det < -1e-6 {
        -1
    } else {
        0
    }
}
