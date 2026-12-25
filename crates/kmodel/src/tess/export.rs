//! Plain mesh file formats, deterministic for a given mesh.

use super::Mesh;

impl Mesh {
    /// The mesh as Wavefront OBJ text: every position, then every triangle.
    /// Coordinates are written so that they read back to the same value.
    pub fn to_obj(&self) -> String {
        let mut out = String::new();
        for p in &self.positions {
            out.push_str(&format!("v {:?} {:?} {:?}\n", p.x, p.y, p.z));
        }
        for t in &self.triangles {
            out.push_str(&format!("f {} {} {}\n", t[0] + 1, t[1] + 1, t[2] + 1));
        }
        out
    }

    /// The mesh as binary STL: an 80-byte header, a little-endian `u32`
    /// count, then per triangle its unit normal and corners as `f32`
    /// triples and a zero attribute word. Coordinates round to `f32`.
    pub fn to_stl(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(84 + 50 * self.triangles.len());
        let mut header = [0_u8; 80];
        let label = b"geocore binary STL";
        header[..label.len()].copy_from_slice(label);
        out.extend_from_slice(&header);
        // The triangle budget fits in `u32` (see `TessOptions`).
        out.extend_from_slice(&(self.triangles.len() as u32).to_le_bytes());
        for t in &self.triangles {
            let [a, b, c] = t.map(|v| self.positions[v as usize]);
            let normal = (b - a).cross(c - a).normalized().unwrap_or_default();
            for value in [normal, a, b, c] {
                for coordinate in value.to_array() {
                    out.extend_from_slice(&(coordinate as f32).to_le_bytes());
                }
            }
            out.extend_from_slice(&[0, 0]);
        }
        out
    }
}
