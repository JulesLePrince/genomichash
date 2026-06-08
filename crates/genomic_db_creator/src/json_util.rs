use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::Path;
use serde_json::Value;

pub fn update_json_file(file_path: &str, key: &str, new_value: Value) -> Result<(), Box<dyn std::error::Error>> {
    let path = Path::new(file_path);

    // 1. Create the file with an empty JSON object if it doesn't exist
    if !path.exists() {
        let mut file = File::create(path)?;
        file.write_all(b"{}")?; // Initialize as empty JSON object
    }

    // 2. Read the existing JSON file content
    let mut file = File::open(path)?;
    let mut contents = String::new();
    file.read_to_string(&mut contents)?;

    // 3. Parse the string into a mutable serde_json::Value
    let mut json_data: Value = serde_json::from_str(&contents)?;

    // 4. Ensure it's actually a JSON object, then insert/update the data
    if let Some(obj) = json_data.as_object_mut() {
        obj.insert(key.to_string(), new_value);
    } else {
        return Err("Target file is valid JSON, but it is not a JSON Object (it might be an array or primitive)".into());
    }

    // 5. Save the modified JSON back to the file (overwriting the old content)
    let mut file = File::create(path)?; // Truncates the file so we start fresh
    let pretty_json = serde_json::to_string_pretty(&json_data)?;
    file.write_all(pretty_json.as_bytes())?;

    Ok(())
}
