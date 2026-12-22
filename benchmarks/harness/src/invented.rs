//! INVENTED data for the tests, from a seed: nothing here is read from, copied from or derived from any Kinase Library,
//! OmniPath, STRING, curated-pair or pynetworkin value.
//!
//! [`generate`] makes a table of rows (every kinase scored at every site), a set of curated positives, and two
//! networks. The motif columns carry **no** information about the label (a uniform percentile and a normal log2 score
//! drawn independently of it), so a model that improves on them must have got the improvement from the network. With
//! [`Signal::Planted`] the networks contain an edge between each curated kinase and its substrate protein (a part of
//! them for the STRING-like network), plus random edges; with [`Signal::Noise`] the networks have the same number of
//! edges, drawn independently of the labels. Running the harness on both shows that it can tell the two apart.
//!
//! The generator is the "committed seeded script" of the task: the same arguments give the same data.

use crate::run::FamilyInfo;
use crate::table::{ReadStats, Table};
use ptmlink::context::{EdgeListOptions, Graph, read_edge_list};
use std::path::Path;

/// Whether the networks carry the labels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Signal {
    /// Edges between curated kinases and their substrate proteins.
    Planted,
    /// Edges drawn independently of the labels.
    Noise,
}

/// SplitMix64 (the same generator the folds use, restated: the library's is not public).
#[derive(Debug, Clone)]
pub struct Rng(pub u64);

impl Rng {
    /// Next 64 bits.
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in [0, 1).
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Uniform in `0..n`.
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }

    /// Standard normal by Box-Muller.
    pub fn normal(&mut self) -> f64 {
        let (u, v) = (self.unit().max(1e-12), self.unit());
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }
}

/// One undirected edge between two accessions.
pub type Edge = (String, String, f64);

/// The invented data.
pub struct Invented {
    /// The rows.
    pub table: Table,
    /// A family for each kinase (two families, alternating).
    pub family: FamilyInfo,
    /// Edges of the OmniPath-like network (weights in (0, 1]).
    pub omnipath_edges: Vec<Edge>,
    /// Edges of the STRING-like network with their `combined_score` (0 to 1000).
    pub string_edges: Vec<(String, String, u32)>,
}

/// Kinase accession `Q0K000`..: a valid canonical accession.
pub fn kinase_acc(i: usize) -> String {
    format!("Q0K{i:03}")
}

/// Protein accession `Q0P000`...
pub fn protein_acc(i: usize) -> String {
    format!("Q0P{i:03}")
}

/// Make the data: `kinases` kinases, `sites` sites (two per protein), every kinase scored at every site; each site has
/// 1 to 3 curated kinases.
pub fn generate(kinases: usize, sites: usize, signal: Signal, seed: u64) -> Invented {
    let mut rng = Rng(seed);
    let proteins = sites.div_ceil(2);
    let site_ids: Vec<String> = (0..sites)
        .map(|s| format!("{}-S-{}-phospho", protein_acc(s / 2), 10 + 10 * (s % 2)))
        .collect();
    let mut t = Table {
        site: Vec::new(),
        kinase: Vec::new(),
        protein: Vec::new(),
        label: Vec::new(),
        percentile: Vec::new(),
        log2_score: Vec::new(),
        sites: site_ids,
        kinases: (0..kinases).map(kinase_acc).collect(),
        kinase_gene: (0..kinases).map(|i| Some(format!("GENE{i}"))).collect(),
        kinase_type: vec!["ser_thr".into(); kinases],
        proteins: (0..proteins).map(protein_acc).collect(),
        kinase_gate: None,
        stats: ReadStats::default(),
    };
    let mut positives: Vec<(usize, usize)> = Vec::new(); // (kinase, protein)
    for s in 0..sites {
        let n_pos = 1 + rng.below(3);
        let mut chosen: Vec<usize> = Vec::new();
        while chosen.len() < n_pos {
            let k = rng.below(kinases);
            if !chosen.contains(&k) {
                chosen.push(k);
            }
        }
        for k in 0..kinases {
            let label = chosen.contains(&k);
            if label {
                positives.push((k, s / 2));
                t.stats.positives += 1;
            } else {
                t.stats.negatives += 1;
            }
            t.site.push(s as u32);
            t.kinase.push(k as u32);
            t.protein.push((s / 2) as u32);
            t.label.push(label);
            // motif columns: independent of the label on purpose
            t.percentile.push(rng.unit() * 100.0);
            t.log2_score.push(rng.normal());
        }
    }
    t.stats.sites_used = sites as u64;
    t.stats.links_read = t.n() as u64;
    positives.sort_unstable();
    positives.dedup();
    let n_rand_om = 3 * positives.len();
    let mut omni: Vec<Edge> = Vec::new();
    let mut string: Vec<(String, String, u32)> = Vec::new();
    if signal == Signal::Planted {
        for (k, p) in &positives {
            omni.push((kinase_acc(*k), protein_acc(*p), 0.9));
            if rng.unit() < 0.6 {
                string.push((kinase_acc(*k), protein_acc(*p), 600 + rng.below(350) as u32));
            }
        }
    } else {
        // the same number of edges, between random kinase-protein pairs
        for _ in 0..positives.len() {
            omni.push((
                kinase_acc(rng.below(kinases)),
                protein_acc(rng.below(proteins)),
                0.9,
            ));
            if rng.unit() < 0.6 {
                string.push((
                    kinase_acc(rng.below(kinases)),
                    protein_acc(rng.below(proteins)),
                    600 + rng.below(350) as u32,
                ));
            }
        }
    }
    // random background edges, protein-protein, kinase-kinase and kinase-protein, in both signals
    for _ in 0..n_rand_om {
        let (a, b) = (rng.below(kinases + proteins), rng.below(kinases + proteins));
        if a == b {
            continue;
        }
        let name = |i: usize| {
            if i < kinases {
                kinase_acc(i)
            } else {
                protein_acc(i - kinases)
            }
        };
        omni.push((name(a), name(b), 0.3 + 0.6 * rng.unit()));
        string.push((name(a), name(b), 150 + rng.below(700) as u32));
    }
    let family = FamilyInfo {
        names: vec!["FAMILY_X".into(), "FAMILY_Y".into()],
        per_kinase: (0..kinases).map(|i| (i % 2) as u32).collect(),
        source: "invented: alternating families".into(),
        unknown: 0,
    };
    Invented {
        table: t,
        family,
        omnipath_edges: omni,
        string_edges: string,
    }
}

/// Write edges as an edge-list CSV (`a,b,weight`) and read them back with the library's reader.
///
/// # Errors
/// The file could not be written or read.
pub fn graph_from_edges(dir: &Path, name: &str, edges: &[Edge]) -> Result<Graph, String> {
    let p = dir.join(name);
    let mut text = String::from("a,b,weight\n");
    for (a, b, w) in edges {
        text.push_str(&format!("{a},{b},{w}\n"));
    }
    std::fs::write(&p, text).map_err(|e| e.to_string())?;
    read_edge_list(&p, &EdgeListOptions::default()).map_err(|e| e.to_string())
}

/// The STRING-like graph for a threshold: the edges with `combined_score >= threshold`, weight `score / 1000`.
///
/// # Errors
/// As [`graph_from_edges`].
pub fn string_graph(
    dir: &Path,
    edges: &[(String, String, u32)],
    threshold: u32,
) -> Result<Graph, String> {
    let kept: Vec<Edge> = edges
        .iter()
        .filter(|e| e.2 >= threshold)
        .map(|e| (e.0.clone(), e.1.clone(), f64::from(e.2) / 1000.0))
        .collect();
    graph_from_edges(dir, &format!("string_{threshold}.csv"), &kept)
}

/// An INVENTED pynetworkin-shaped result file for the table: the 18 columns of the verified format, a NetworKIN score
/// for a random part of the pairs (at least 0.02), higher for the curated pairs when `informative`.
pub fn pynetworkin_file(t: &Table, seed: u64, informative: bool) -> String {
    let mut rng = Rng(seed);
    let mut out = crate::pynetworkin::COLUMNS.join("\t");
    out.push('\n');
    for i in 0..t.n() {
        let boost = if informative && t.label[i] { 0.5 } else { 0.0 };
        let s = rng.unit() * 0.4 + boost;
        if rng.unit() < 0.5 && s >= 0.02 {
            let prot = &t.proteins[t.protein[i] as usize];
            let site = &t.sites[t.site[i] as usize];
            let pos: Vec<&str> = site.split('-').collect();
            let gene = t.kinase_gene[t.kinase[i] as usize]
                .clone()
                .unwrap_or_default();
            let cells = [
                prot.as_str(),
                &format!("{}{}", pos[1], pos[2]),
                "KIN",
                &gene,
                &gene,
                &format!("{s:.4}"),
                "0.5",
                "0.5",
                "9606.ENSPA",
                "9606.ENSPB",
                prot.as_str(),
                &gene,
                "invented description",
                "invented description",
                "AAAAAAAsAAAAAAA",
                "notdef",
                "False",
                "",
            ];
            out.push_str(&cells.join("\t"));
            out.push('\n');
        }
    }
    out
}
