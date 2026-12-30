//! The reference of the scene files, generated from the types in `configuration`: a JSON Schema
//! for editors and a page to read. The test here fails when they are out of date; to rewrite them:
//!
//! ```sh
//! UPDATE_DOCS=1 cargo test configuration_docs
//! ```

use crate::configuration::RenderConfig;
use serde_json::Value;
use std::fmt::Write;

/// The name in a reference such as `#/$defs/TextureConfig`, also where it is wrapped to carry a
/// description or a default, or may be null.
fn referenced(schema: &Value) -> Option<&str> {
    if let Some(reference) = schema["$ref"].as_str() {
        return reference.rsplit('/').next();
    }
    ["anyOf", "allOf"]
        .iter()
        .find_map(|key| schema[key].as_array()?.iter().find_map(referenced))
}

fn type_name(schema: &Value) -> String {
    if let Some(name) = referenced(schema) {
        return format!("[{name}](#{})", name.to_lowercase());
    }
    let kind = match &schema["type"] {
        // An optional value is its type or null.
        Value::Array(kinds) => kinds.iter().find(|kind| *kind != "null"),
        kind => Some(kind),
    };
    match kind.and_then(Value::as_str) {
        Some("array") => {
            let count = schema["maxItems"].as_u64();
            let item = match schema["prefixItems"].as_array() {
                Some(items) => type_name(&items[0]),
                None => type_name(&schema["items"]),
            };
            count.map_or(format!("list of {item}"), |n| format!("{n} × {item}"))
        }
        Some(kind) => kind.to_string(),
        None => panic!("no name for the type {schema}"),
    }
}

/// A description in one line of a table or paragraph.
fn description(schema: &Value) -> String {
    let text = schema["description"].as_str().unwrap_or_default();
    let paragraphs = text.split("\n\n").map(|p| p.replace('\n', " "));
    paragraphs.collect::<Vec<_>>().join("<br>").replace('|', "\\|")
}

fn write_fields(schema: &Value, page: &mut String) {
    let Some(fields) = schema["properties"].as_object() else {
        return;
    };
    let required = schema["required"].as_array();
    page.push_str("| Field | Type | Default | |\n|---|---|---|---|\n");
    for (name, field) in fields {
        let default = match &field["default"] {
            _ if required.is_some_and(|r| r.iter().any(|r| r == name)) => "required".to_string(),
            Value::Null => "none".to_string(),
            // A whole table of defaults: they are listed with its own type.
            Value::Object(_) => "its defaults".to_string(),
            value => format!("`{value}`"),
        };
        let (kind, text) = (type_name(field), description(field));
        writeln!(page, "| `{name}` | {kind} | {default} | {text} |").unwrap();
    }
    page.push('\n');
}

fn write_type(name: &str, schema: &Value, page: &mut String) {
    writeln!(page, "## {name}\n\n{}\n", description(schema)).unwrap();
    write_fields(schema, page);
    for variant in schema["oneOf"].as_array().into_iter().flatten() {
        // A variant is its name, a list of names, or a table with its name as the only key.
        let names = variant["const"].as_str().into_iter();
        let names = names.chain(variant["enum"].as_array().into_iter().flatten().flat_map(Value::as_str));
        for name in names {
            writeln!(page, "### `{name}`\n\n{}\n", description(variant)).unwrap();
        }
        for (name, fields) in variant["properties"].as_object().into_iter().flatten() {
            writeln!(page, "### `{name}`\n\n{}\n", description(variant)).unwrap();
            write_fields(fields, page);
        }
    }
    for name in schema["enum"].as_array().into_iter().flatten() {
        writeln!(page, "- `{}`", name.as_str().unwrap()).unwrap();
    }
}

fn page(schema: &Value) -> String {
    let mut page = String::from(
        "# Scene file reference\n\n\
         Generated from `src/configuration.rs`, see `src/configuration_docs.rs`. Do not edit.\n\n\
         [`scene-file.schema.json`](./scene-file.schema.json) holds the same as a JSON Schema. \
         Editors with a TOML language server (Even Better TOML, Taplo) complete and check a \
         scene file that starts with\n\n\
         ```toml\n#:schema ../docs/scene-file.schema.json\n```\n\n\
         Types with variants are written as `[geometry_type.KerrBL]`, or, for variants without \
         fields, as `geometry_type = \"Euclidean\"`.\n\n",
    );
    write_type("RenderConfig", schema, &mut page);
    for (name, definition) in schema["$defs"].as_object().unwrap() {
        write_type(name, definition, &mut page);
    }
    page.trim_end().to_string() + "\n"
}

#[test]
fn scene_file_reference_is_up_to_date() {
    let schema = serde_json::to_value(schemars::schema_for!(RenderConfig)).unwrap();
    let json = serde_json::to_string_pretty(&schema).unwrap() + "\n";
    for (file, expected) in [
        ("docs/scene-file.schema.json", json),
        ("docs/scene-file.md", page(&schema)),
    ] {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(file);
        if std::env::var_os("UPDATE_DOCS").is_some() {
            std::fs::write(&path, expected).unwrap();
        } else {
            let current = std::fs::read_to_string(&path).unwrap_or_default();
            assert!(
                current.replace("\r\n", "\n") == expected,
                "{file} is out of date, run: UPDATE_DOCS=1 cargo test configuration_docs"
            );
        }
    }
}
