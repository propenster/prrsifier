use anyhow::{Result, anyhow};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct Node {
    pub name: Option<String>,
    pub branch: f64,
    pub children: Vec<usize>,
    pub parent: Option<usize>,
}

pub struct Tree {
    pub nodes: Vec<Node>,
    pub root: usize,
    pub tip_lookup: HashMap<String, usize>,
}

impl Tree {
    pub fn parse(newick: &str) -> Result<Self> {
        let mut nodes = Vec::new();
        let root_idx = 0;
        nodes.push(Node {
            name: None,
            branch: 0.0,
            children: Vec::new(),
            parent: None,
        });

        let mut current = root_idx;
        let mut buffer = String::new();
        let mut reading_branch = false;

        for c in newick.chars() {
            match c {
                '(' => {
                    let new_idx = nodes.len();
                    nodes.push(Node {
                        name: None,
                        branch: 0.0,
                        children: Vec::new(),
                        parent: Some(current),
                    });
                    nodes[current].children.push(new_idx);
                    current = new_idx;
                }
                ',' | ')' | ';' => {
                    // Process whatever is in the buffer before moving on
                    if !buffer.is_empty() {
                        if reading_branch {
                            nodes[current].branch = buffer.parse().unwrap_or(0.0);
                        } else {
                            nodes[current].name = Some(buffer.trim_matches('\'').to_string());
                        }
                        buffer.clear();
                        reading_branch = false;
                    }

                    if c == ',' {
                        let parent = nodes[current]
                            .parent
                            .ok_or_else(|| anyhow!("Unexpected ','"))?;
                        let new_idx = nodes.len();
                        nodes.push(Node {
                            name: None,
                            branch: 0.0,
                            children: Vec::new(),
                            parent: Some(parent),
                        });
                        nodes[parent].children.push(new_idx);
                        current = new_idx;
                    } else if c == ')' {
                        current = nodes[current]
                            .parent
                            .ok_or_else(|| anyhow!("Unexpected ')'"))?;
                    } else if c == ';' {
                        break;
                    }
                }
                ':' => {
                    if !buffer.is_empty() {
                        nodes[current].name = Some(buffer.trim_matches('\'').to_string());
                        buffer.clear();
                    }
                    reading_branch = true;
                }
                _ if c.is_whitespace() => {}
                _ => {
                    buffer.push(c);
                }
            }
        }

        let mut tip_lookup = HashMap::new();
        for (i, node) in nodes.iter().enumerate() {
            if node.children.is_empty() {
                if let Some(ref name) = node.name {
                    tip_lookup.insert(name.clone(), i);
                }
            }
        }

        Ok(Tree {
            nodes,
            root: root_idx,
            tip_lookup,
        })
    }

    pub fn is_tip(&self, i: usize) -> bool {
        self.nodes[i].children.is_empty()
    }
}
