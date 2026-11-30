//! A minimal reader for triangle meshes in Wavefront OBJ files: vertex positions (`v`), texture
//! coordinates (`vt`) and faces (`f`). Polygons are split into fans of triangles. Normals,
//! groups, materials and everything else are ignored.

/// One triangle of a mesh file: its vertices and, if every corner has one, texture coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct ObjTriangle {
    pub vertices: [(f64, f64, f64); 3],
    pub uvs: Option<[(f64, f64); 3]>,
}

/// Read the triangles of the OBJ file at `path`.
pub fn load(path: &str) -> Result<Vec<ObjTriangle>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read {path:?}: {e}"))?;
    parse(&text).map_err(|e| format!("{path:?}: {e}"))
}

/// The triangles of an OBJ document, in the order of its faces.
pub fn parse(text: &str) -> Result<Vec<ObjTriangle>, String> {
    let mut positions: Vec<(f64, f64, f64)> = Vec::new();
    let mut uvs: Vec<(f64, f64)> = Vec::new();
    let mut triangles = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let error = |message: String| format!("line {}: {message}", index + 1);
        let mut fields = line.split_whitespace();
        match fields.next() {
            Some("v") => {
                let [x, y, z] = numbers(&mut fields).map_err(error)?;
                positions.push((x, y, z));
            }
            Some("vt") => {
                // An optional third coordinate is ignored.
                let [u, v] = numbers(&mut fields).map_err(error)?;
                uvs.push((u, v));
            }
            Some("f") => {
                let corners = fields
                    .map(|corner| {
                        let mut indices = corner.split('/');
                        let position = resolve(indices.next(), positions.len(), "vertex")?
                            .ok_or_else(|| format!("face corner {corner:?} has no vertex"))?;
                        let uv = resolve(indices.next(), uvs.len(), "texture coordinate")?;
                        Ok((positions[position], uv.map(|i| uvs[i])))
                    })
                    .collect::<Result<Vec<_>, String>>()
                    .map_err(error)?;
                if corners.len() < 3 {
                    return Err(error(format!(
                        "a face needs 3 corners, got {}",
                        corners.len()
                    )));
                }
                for k in 1..corners.len() - 1 {
                    let fan = [&corners[0], &corners[k], &corners[k + 1]];
                    triangles.push(ObjTriangle {
                        vertices: fan.map(|c| c.0),
                        uvs: match fan.map(|c| c.1) {
                            [Some(a), Some(b), Some(c)] => Some([a, b, c]),
                            _ => None,
                        },
                    });
                }
            }
            _ => {}
        }
    }
    Ok(triangles)
}

/// The first `N` fields as numbers; further fields are ignored.
fn numbers<'a, const N: usize>(
    fields: &mut impl Iterator<Item = &'a str>,
) -> Result<[f64; N], String> {
    let mut values = [0.0; N];
    for value in &mut values {
        let field = fields
            .next()
            .ok_or_else(|| format!("expected {N} coordinates"))?;
        *value = field
            .parse()
            .map_err(|_| format!("{field:?} is not a number"))?;
    }
    Ok(values)
}

/// The zero-based index an OBJ index refers to: indices count from 1, negative ones back from
/// the latest element. `None` for an absent or empty field.
fn resolve(field: Option<&str>, count: usize, what: &str) -> Result<Option<usize>, String> {
    let Some(field) = field.filter(|f| !f.is_empty()) else {
        return Ok(None);
    };
    let index: i64 = field
        .parse()
        .map_err(|_| format!("{field:?} is not a {what} index"))?;
    let resolved = if index > 0 {
        index - 1
    } else {
        count as i64 + index
    };
    if index == 0 || resolved < 0 || resolved >= count as i64 {
        return Err(format!(
            "{what} index {index} is out of range ({count} defined so far)"
        ));
    }
    Ok(Some(resolved as usize))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_vertices_texture_coordinates_and_faces() {
        let text = "# a square\n\
                    o square\n\
                    v 0 0 0\n\
                    v 1 0 0\n\
                    v 1 1 0 1.0\n\
                    v 0 1 0\n\
                    vt 0 0\n\
                    vt 1 0\n\
                    vt 1 1 0\n\
                    vt 0 1\n\
                    vn 0 0 1\n\
                    s off\n\
                    f 1/1/1 2/2/1 3/3/1\n\
                    f -4/-4 -2/-2 -1/-1\n";
        let triangles = parse(text).unwrap();
        assert_eq!(
            triangles,
            vec![
                ObjTriangle {
                    vertices: [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0)],
                    uvs: Some([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]),
                },
                ObjTriangle {
                    vertices: [(0.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0)],
                    uvs: Some([(0.0, 0.0), (1.0, 1.0), (0.0, 1.0)]),
                },
            ]
        );
    }

    #[test]
    fn polygons_become_fans_and_missing_texture_coordinates_none() {
        let text = "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv -1 1 0\nf 1 2 3 4 5\nf 1//1 2//1 3//1\n";
        let triangles = parse(text).unwrap();
        assert_eq!(triangles.len(), 4);
        assert_eq!(triangles[2].vertices[0], (0.0, 0.0, 0.0));
        assert_eq!(triangles[2].vertices[2], (-1.0, 1.0, 0.0));
        assert!(triangles.iter().all(|t| t.uvs.is_none()));
    }

    #[test]
    fn malformed_lines_are_reported_with_their_number() {
        for (text, expected) in [
            ("v 0 0\n", "line 1: expected 3 coordinates"),
            ("v 0 0 0\nv 1 x 0\n", "line 2: \"x\" is not a number"),
            (
                "v 0 0 0\nv 1 0 0\nf 1 2\n",
                "line 3: a face needs 3 corners, got 2",
            ),
            (
                "v 0 0 0\nf 1 2 3\n",
                "line 2: vertex index 2 is out of range",
            ),
            (
                "v 0 0 0\nf 0 1 1\n",
                "line 2: vertex index 0 is out of range",
            ),
            (
                "v 0 0 0\nvt 0 0\nf 1/2 1/1 1/1\n",
                "line 3: texture coordinate index 2",
            ),
        ] {
            let error = parse(text).unwrap_err();
            assert!(error.starts_with(expected), "{error}");
        }
    }
}
