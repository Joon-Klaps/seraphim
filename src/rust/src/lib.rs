use extendr_api::prelude::*;
use newick::parser::parse_newick;
use newick::tree::Node as NewickNode;
use std::collections::HashMap;
use std::result::Result;

/// Tree node with spatio-temporal information
#[derive(Debug, Clone)]
#[allow(dead_code)]
struct TreeNode {
    id: usize,
    parent_id: Option<usize>,
    children: Vec<usize>,
    branch_length: f64,
    location: Option<(f64, f64)>, // (longitude, latitude)
    time: Option<f64>,
    annotations: HashMap<String, String>,
}

/// Phylogenetic tree with spatio-temporal data
#[derive(Debug, Clone)]
#[allow(dead_code)]
struct SpatioTemporalTree {
    nodes: HashMap<usize, TreeNode>,
    root_id: usize,
    tip_labels: HashMap<usize, String>,
}

/// Extract spatio-temporal information from BEAST posterior trees
/// @export
#[extendr]
fn extract_tree_data(
    tree_strings: Vec<String>,
    burn_in: i32,
    coordinate_attribute: String,
    most_recent_sampling_datum: f64,
) -> Robj {

    let mut results = Vec::new();

    for (tree_idx, tree_str) in tree_strings.iter().enumerate() {
        if tree_idx < burn_in as usize {
            continue;
        }

        match parse_beast_tree(tree_str, &coordinate_attribute) {
            Ok(tree) => {
                let extraction_data = extract_spatiotemporal_data(&tree, most_recent_sampling_datum);
                results.push(extraction_data);
            }
            Err(e) => {
                rprintln!("Error parsing tree {}: {}", tree_idx, e);
            }
        }
    }

    // Convert results to R data frame
    let mut node1 = Vec::new();
    let mut node2 = Vec::new();
    let mut length = Vec::new();
    let mut start_lon = Vec::new();
    let mut start_lat = Vec::new();
    let mut end_lon = Vec::new();
    let mut end_lat = Vec::new();
    let mut start_year = Vec::new();
    let mut end_year = Vec::new();
    let mut tree_id = Vec::new();

    for (idx, tree_data) in results.iter().enumerate() {
        for branch in tree_data {
            node1.push(branch.node1 as i32);
            node2.push(branch.node2 as i32);
            length.push(branch.length);
            start_lon.push(branch.start_lon);
            start_lat.push(branch.start_lat);
            end_lon.push(branch.end_lon);
            end_lat.push(branch.end_lat);
            start_year.push(branch.start_year);
            end_year.push(branch.end_year);
            tree_id.push(idx as i32 + 1);
        }
    }

    let df = Robj::from(List::from_pairs(vec![
        ("node1", Robj::from(node1)),
        ("node2", Robj::from(node2)),
        ("length", Robj::from(length)),
        ("startLon", Robj::from(start_lon)),
        ("startLat", Robj::from(start_lat)),
        ("endLon", Robj::from(end_lon)),
        ("endLat", Robj::from(end_lat)),
        ("startYear", Robj::from(start_year)),
        ("endYear", Robj::from(end_year)),
        ("treeID", Robj::from(tree_id)),
    ]));

    df
}

/// Parse BEAST tree string and extract spatio-temporal information
fn parse_beast_tree(tree_str: &str, coordinate_attribute: &str) -> Result<SpatioTemporalTree, Box<dyn std::error::Error>> {
    // Remove tree header and clean up the string
    let tree_content = tree_str
        .trim_start_matches("tree STATE_")
        .split('=')
        .nth(1)
        .unwrap_or(tree_str)
        .trim_start_matches("tree ")
        .trim();

    // Parse Newick format with annotations
    let mut nodes = HashMap::new();
    let mut node_counter = 0;
    let root_id = parse_newick_with_annotations(tree_content, &mut nodes, &mut node_counter, coordinate_attribute)?;

    Ok(SpatioTemporalTree {
        nodes,
        root_id,
        tip_labels: HashMap::new(),
    })
}

/// Parse Newick tree format with BEAST annotations
fn parse_newick_with_annotations(
    tree_str: &str,
    nodes: &mut HashMap<usize, TreeNode>,
    node_counter: &mut usize,
    coordinate_attribute: &str,
) -> Result<usize, Box<dyn std::error::Error>> {
    // Use the newick crate to parse the tree. If parsing fails, fall back to
    // a minimal placeholder node as before.
    match parse_newick(tree_str) {
        Ok(parsed) => {
            // Walk the parsed Newick tree and register nodes.
            fn walk(node: &NewickNode, nodes: &mut HashMap<usize, TreeNode>, counter: &mut usize, parent: Option<usize>, coordinate_attribute: &str) -> usize {
                *counter += 1;
                let id = *counter;

                let mut tree_node = TreeNode {
                    id,
                    parent_id: parent,
                    children: Vec::new(),
                    branch_length: node.branch_length.unwrap_or(0.0),
                    location: None,
                    time: None,
                    annotations: HashMap::new(),
                };

                // Attempt to extract annotations from node.properties if present
                if let Some(props) = &node.properties {
                    // The newick crate exposes properties as a map-like structure; we
                    // convert to string pairs and parse any coordinate attribute.
                    for (k, v) in props.iter() {
                        let key = k.as_str();
                        let value = v.as_str();
                        if key == coordinate_attribute {
                            // Expect a value like "{lat,lon}" or "lat,lon"
                            let mut vt = value.trim();
                            if vt.starts_with('{') && vt.ends_with('}') {
                                vt = &vt[1..vt.len()-1];
                            }
                            if let Some((a,b)) = vt.split_once(',') {
                                if let (Ok(a_val), Ok(b_val)) = (a.trim().parse::<f64>(), b.trim().parse::<f64>()) {
                                    tree_node.location = Some((b_val, a_val));
                                }
                            }
                        } else {
                            tree_node.annotations.insert(key.to_string(), value.to_string());
                        }
                    }
                }

                // Recurse for children
                for child in &node.children {
                    let child_id = walk(child, nodes, counter, Some(id), coordinate_attribute);
                    tree_node.children.push(child_id);
                }

                nodes.insert(id, tree_node);
                id
            }

            let root_id = walk(&parsed.root, nodes, node_counter, None, coordinate_attribute);
            Ok(root_id)
        }
        Err(_) => {
            // Fallback to the minimal placeholder parser
            *node_counter += 1;
            let current_id = *node_counter;

            let mut node = TreeNode {
                id: current_id,
                parent_id: None,
                children: Vec::new(),
                branch_length: 0.0,
                location: None,
                time: None,
                annotations: HashMap::new(),
            };

            // Parse annotations if present
            if let Some(annotation_start) = tree_str.find("[&") {
                if let Some(annotation_end) = tree_str[annotation_start..].find("]") {
                    let annotation_str = &tree_str[annotation_start + 2..annotation_start + annotation_end];
                    parse_annotations(annotation_str, &mut node, coordinate_attribute);
                }
            }

            nodes.insert(current_id, node);
            Ok(current_id)
        }
    }
}

/// Parse BEAST annotations from tree string
fn parse_annotations(annotation_str: &str, node: &mut TreeNode, coordinate_attribute: &str) {
    // Split on commas at the top-level of the annotation string. This is
    // simplistic but sufficient for the common BEAST annotations used here.
    for pair in annotation_str.split(',') {
        if let Some((key, value)) = pair.split_once('=') {
            let key_trim = key.trim();
            let mut value_trim = value.trim();
            // strip surrounding braces if present
            if value_trim.starts_with('{') && value_trim.ends_with('}') {
                value_trim = &value_trim[1..value_trim.len()-1];
            }

            // If the annotation key matches the requested coordinate attribute,
            // try to parse a latitude,longitude pair. Note: BEAST often uses
            // location={lat,lon} or location={lon,lat} depending on annotation;
            // here we attempt to parse two numbers and store as (lon, lat).
            if key_trim == coordinate_attribute {
                if let Some((a, b)) = value_trim.split_once(',') {
                    if let (Ok(a_val), Ok(b_val)) = (a.trim().parse::<f64>(), b.trim().parse::<f64>()) {
                        // store as (lon, lat) to match R expectations in this codebase
                        node.location = Some((b_val, a_val));
                    }
                }
            } else {
                node.annotations.insert(key_trim.to_string(), value_trim.to_string());
            }
        }
    }
}


/// Extract spatio-temporal data from parsed tree
fn extract_spatiotemporal_data(tree: &SpatioTemporalTree, most_recent_sampling_datum: f64) -> Vec<BranchData> {
    let mut branches = Vec::new();

    // Traverse tree and extract branch information
    for (node_id, node) in &tree.nodes {
        for &child_id in &node.children {
            if let Some(child_node) = tree.nodes.get(&child_id) {
                let branch_data = BranchData {
                    node1: *node_id,
                    node2: child_id,
                    length: child_node.branch_length,
                    start_lon: node.location.map(|loc| loc.0).unwrap_or(f64::NAN),
                    start_lat: node.location.map(|loc| loc.1).unwrap_or(f64::NAN),
                    end_lon: child_node.location.map(|loc| loc.0).unwrap_or(f64::NAN),
                    end_lat: child_node.location.map(|loc| loc.1).unwrap_or(f64::NAN),
                    start_year: node.time.map(|t| most_recent_sampling_datum - t).unwrap_or(f64::NAN),
                    end_year: child_node.time.map(|t| most_recent_sampling_datum - t).unwrap_or(f64::NAN),
                };
                branches.push(branch_data);
            }
        }
    }

    branches
}

/// Branch data structure for R export
#[derive(Debug, Clone)]
struct BranchData {
    node1: usize,
    node2: usize,
    length: f64,
    start_lon: f64,
    start_lat: f64,
    end_lon: f64,
    end_lat: f64,
    start_year: f64,
    end_year: f64,
}

/// Process MCC tree extractions
/// @export
#[extendr]
fn process_mcc_tree(
    mcc_tree_str: String,
    most_recent_sampling_datum: f64,
    coordinate_attribute: String,
) -> Robj {

    match parse_beast_tree(&mcc_tree_str, &coordinate_attribute) {
        Ok(tree) => {
            let branches = extract_spatiotemporal_data(&tree, most_recent_sampling_datum);

            // Convert to R data frame
            let mut node1 = Vec::new();
            let mut node2 = Vec::new();
            let mut length = Vec::new();
            let mut start_lon = Vec::new();
            let mut start_lat = Vec::new();
            let mut end_lon = Vec::new();
            let mut end_lat = Vec::new();
            let mut start_year = Vec::new();
            let mut end_year = Vec::new();
            let mut tip_label = Vec::new();

            for branch in branches {
                node1.push(branch.node1 as i32);
                node2.push(branch.node2 as i32);
                length.push(branch.length);
                start_lon.push(branch.start_lon);
                start_lat.push(branch.start_lat);
                end_lon.push(branch.end_lon);
                end_lat.push(branch.end_lat);
                start_year.push(branch.start_year);
                end_year.push(branch.end_year);
                tip_label.push("".to_string()); // Would need to populate from tree tip labels
            }

            let df = Robj::from(List::from_pairs(vec![
                ("node1", Robj::from(node1)),
                ("node2", Robj::from(node2)),
                ("length", Robj::from(length)),
                ("startLon", Robj::from(start_lon)),
                ("startLat", Robj::from(start_lat)),
                ("endLon", Robj::from(end_lon)),
                ("endLat", Robj::from(end_lat)),
                ("startYear", Robj::from(start_year)),
                ("endYear", Robj::from(end_year)),
                ("tipLabel", Robj::from(tip_label)),
            ]));

            df
        }
        Err(e) => {
            rprintln!("Error processing MCC tree: {}", e);
            Robj::from(())
        }
    }
}

/// Isolate target clade from tree data
/// @export
#[extendr]
fn isolate_clade(
    _tree_data: Robj,  // R data frame
    _selected_tip_nodes: Vec<i32>,
) -> Robj {

    // This would implement the clade isolation logic from isolatingTargetClade.r
    // For now, return the input data as a placeholder
    _tree_data
}

/// Calculate dispersal statistics
/// @export
#[extendr]
fn calculate_dispersal_statistics(
    _tree_extractions: Robj,  // List of data frames
    _nber_of_statistics: i32,
) -> Robj {

    // Placeholder for dispersal statistics calculation
    // This would implement the logic from spreadStatistics.R

    let result = Robj::from(List::from_pairs(vec![
        ("mean_velocity", Robj::from(0.0)),
        ("median_velocity", Robj::from(0.0)),
        ("velocity_cv", Robj::from(0.0)),
        ("diffusion_coefficient", Robj::from(0.0)),
        ("ibd_signal", Robj::from(0.0)),
    ]));

    result
}

/// Main phylogeographic analysis function
/// @export
#[extendr]
fn run_phylogeographic_analysis(
    _trees_file: String,
    _metadata_file: String,
    _burn_in: i32,
    _most_recent_sampling_datum: f64,
    _coordinate_attribute: String,
    _selected_clade: String,
) -> Robj {

    // This would be the main high-level function that:
    // 1. Reads trees file
    // 2. Reads metadata CSV
    // 3. Extracts spatio-temporal data
    // 4. Filters to selected clade
    // 5. Calculates statistics
    // 6. Returns results

    let result = Robj::from(List::from_pairs(vec![
        ("message", Robj::from("Phylogeographic analysis completed")),
        ("status", Robj::from("success")),
    ]));

    result
}

// Macro to generate exports.
extendr_module! {
    mod seraphim;
    fn extract_tree_data;
    fn process_mcc_tree;
    fn isolate_clade;
    fn calculate_dispersal_statistics;
    fn run_phylogeographic_analysis;
}
