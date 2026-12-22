//! Context columns of the links (spec 5.2, task 8.3): for every (site, kinase) link, how close the kinase is to the
//! site's protein in a protein network, as a random walk with restart from the kinase.
//!
//! ## What a link gets
//!
//! For each network that was given, two columns: `context_<net>` is the raw context `c(k, s) = p_k(s)` of
//! [`rwr_from`](super::rwr_from) (a probability, in [0, 1]) and `context_<net>_dc` is the degree-corrected
//! `c(k, s) / pi(s)` (>= 0; see [`degree_corrected`](super::degree_corrected)). `k` is the node of the link's
//! `enzyme_id` (the UniProt accession of the kinase); `s` is the node of the **site's UniProt accession**. The four
//! columns are, in this order, [`CONTEXT_COLUMNS`]: `context_omnipath`, `context_omnipath_dc`, `context_string`,
//! `context_string_dc`. A network that was **not** given at run time has its two columns **null** on every link (the
//! manifest says that the network was omitted).
//!
//! ## Null is not zero
//!
//! A value is null, and the link is counted with its reason in the manifest, per network, when it cannot be known:
//!
//! | reason | meaning |
//! |---|---|
//! | `no_enzyme_id` | the kinome table has no UniProt accession for the kinase |
//! | `enzyme_id_not_accession` | the kinase's id is not a canonical UniProt accession |
//! | `kinase_not_in_network` | the kinase is not a node of this network |
//! | `no_substrate_accession` | the site has no UniProt accession (a site given only by its window) |
//! | `substrate_not_in_network` | the site's protein is not a node of this network |
//!
//! A raw value of **0** is a real probability: the substrate lies in another connected component than the kinase
//! (unreachable). The degree-corrected value is null when `pi(s) = 0`, that is when the substrate is a node without
//! any edge (an isolated node); these links are counted as `dc_null_substrate_isolated`. A walk that stopped at
//! `max_iter` before reaching `tol` is not hidden: its links are counted as `links_non_converged_source`, and the
//! value is still written.
//!
//! The raw value is clamped to at most 1: the walk preserves the sum of the distribution only up to rounding, and a
//! probability above 1 is not one (the clamp changes a value by at most the rounding error, about 1e-15).
//!
//! ## Cost
//!
//! The walks of all kinases that are nodes of the network are computed once, before the links are written, in
//! parallel ([`rwr_many`]; deterministic for any number of threads). The table holds
//! `8 * kinases * nodes` bytes per network; a link is then two table lookups, so a run streams its links through
//! [`BundleWriter`](crate::io::BundleWriter) as before.
//!
//! ## No defaults
//!
//! The restart probability, tolerance and iteration limit, and for STRING the `combined_score` threshold, have no
//! default (hard rule 5: they come from training folds in a later phase): [`ContextOptions::validate`] refuses a run
//! that has a network and does not give them.

use super::{
    Graph, NetworkError, NetworkKind, RwrParams, RwrTable, StringOptions, read_ptmweave_network,
    read_string, rwr_many, stationary_no_restart,
};
use crate::ids::Accession;
use crate::progress::Progress;
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::PathBuf;
use std::time::Instant;

/// The four context columns of `links.parquet`, in file order.
pub const CONTEXT_COLUMNS: [&str; 4] = [
    "context_omnipath",
    "context_omnipath_dc",
    "context_string",
    "context_string_dc",
];

/// The degree correction, in words, as the manifest records it.
pub const DEGREE_CORRECTION: &str = "context_<network>_dc = context_<network> / pi(substrate), where pi is the stationary distribution of the random walk without restart, normalised within each connected component (pi = weighted degree / component volume); null when pi is 0 (an isolated substrate)";

/// The weight rule, in words, as the manifest records it.
pub const WEIGHTS_RULE: &str = "edge weight in (0, 1]: a score or weight in (0, 1] as given; no score gives 1; a score above 1 gives 1; a non-positive or non-numeric score skips the edge; pairs are undirected and a pair given several times keeps the largest weight";

/// What the caller gives for the context of a run. `None` for a network: it is omitted (its columns are null).
#[derive(Debug, Clone, Default)]
pub struct ContextOptions {
    /// A ptmweave network directory (the OmniPath network).
    pub omnipath: Option<PathBuf>,
    /// The STRING v12 links file (`9606.protein.links.v12.0.txt[.gz]`).
    pub string_links: Option<PathBuf>,
    /// The STRING v12 aliases file (`9606.protein.aliases.v12.0.txt[.gz]`).
    pub string_aliases: Option<PathBuf>,
    /// Keep STRING links with `combined_score >= threshold` (0 to 1000). No default.
    pub string_threshold: Option<u32>,
    /// A strict one-column (`uniprot`) list of UniProt accessions, for example the accessions of the reviewed human
    /// proteome, that chooses between the accessions of a STRING id that has several. With it the known set is this
    /// file plus the kinome; without it, the kinome plus the accessions of the sequence file. An id with one accession
    /// never needs it (spec 5.2, docs/method.md).
    pub string_known: Option<PathBuf>,
    /// The random walk parameters. No default.
    pub rwr: Option<RwrParams>,
}

/// Why the context of a run could not be set up.
#[derive(Debug, thiserror::Error)]
pub enum ContextError {
    /// A network was given without the walk parameters.
    #[error(
        "a network was given but not the random-walk parameters; there is no default for the restart probability, the tolerance or the iteration limit (they are chosen on training folds in the calibration phase)"
    )]
    RwrMissing,
    /// Walk parameters or a STRING threshold were given with no network to use them on.
    #[error("{0} given, but no network (give --omnipath, or --string-links with --string-aliases)")]
    NoNetwork(&'static str),
    /// Only one of the two STRING files.
    #[error(
        "the STRING links file and the STRING aliases file go together; one of them is missing"
    )]
    StringPair,
    /// STRING without a threshold.
    #[error(
        "STRING: no combined_score threshold given; there is no default (it is chosen on training folds in the calibration phase)"
    )]
    StringThresholdUnset,
    /// A network file could not be read.
    #[error("{network}: {source}")]
    Network {
        /// `omnipath` or `string`.
        network: &'static str,
        /// What went wrong.
        #[source]
        source: NetworkError,
    },
    /// The `--string-known` list could not be read.
    #[error("--string-known {path}: {message}")]
    KnownFile {
        /// The file.
        path: String,
        /// What was wrong.
        message: String,
    },
    /// The network reader needs a build with a feature that is off.
    #[error("{0}")]
    Unavailable(&'static str),
}

impl ContextOptions {
    /// True when no network is given (and so there is no context to compute).
    pub fn is_empty(&self) -> bool {
        self.omnipath.is_none() && self.string_links.is_none() && self.string_aliases.is_none()
    }

    /// Check the options before any work is done: a network needs the walk parameters, STRING needs both its files and
    /// a threshold; parameters without a network are refused rather than ignored.
    pub fn validate(&self) -> Result<(), ContextError> {
        if self.string_known.is_some()
            && (self.string_links.is_none() || self.string_aliases.is_none())
        {
            return Err(ContextError::NoNetwork("a STRING known-accession list"));
        }
        if self.is_empty() {
            if self.rwr.is_some() {
                return Err(ContextError::NoNetwork("random-walk parameters"));
            }
            if self.string_threshold.is_some() {
                return Err(ContextError::NoNetwork("a STRING threshold"));
            }
            return Ok(());
        }
        if self.rwr.is_none() {
            return Err(ContextError::RwrMissing);
        }
        if self.string_links.is_some() != self.string_aliases.is_some() {
            return Err(ContextError::StringPair);
        }
        if self.string_links.is_some() && self.string_threshold.is_none() {
            return Err(ContextError::StringThresholdUnset);
        }
        if self.string_links.is_none() && self.string_threshold.is_some() {
            return Err(ContextError::NoNetwork("a STRING threshold"));
        }
        Ok(())
    }
}

/// The kinases whose walks are computed: their distinct UniProt accessions, and how many kinases have none.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct KinaseSet {
    ids: BTreeSet<String>,
    without_accession: usize,
}

impl KinaseSet {
    /// From the enzyme id of each kinase (`None` or empty: the kinase has no accession, counted).
    pub fn new<'a>(ids: impl IntoIterator<Item = Option<&'a str>>) -> KinaseSet {
        let mut set = KinaseSet::default();
        for id in ids {
            match id.map(str::trim).filter(|s| !s.is_empty()) {
                Some(s) => {
                    set.ids.insert(s.to_string());
                }
                None => set.without_accession += 1,
            }
        }
        set
    }

    /// The distinct accession texts, sorted.
    pub fn ids(&self) -> impl Iterator<Item = &str> {
        self.ids.iter().map(String::as_str)
    }

    /// Kinases with no accession.
    pub fn without_accession(&self) -> usize {
        self.without_accession
    }
}

/// Which network.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Net {
    Omnipath,
    String,
}

impl Net {
    fn name(self) -> &'static str {
        match self {
            Net::Omnipath => "omnipath",
            Net::String => "string",
        }
    }
}

/// Why a context value is null.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Null {
    NoEnzymeId,
    EnzymeIdNotAccession,
    KinaseNotInNetwork,
    NoSubstrateAccession,
    SubstrateNotInNetwork,
}

impl Null {
    fn code(self) -> &'static str {
        match self {
            Null::NoEnzymeId => "no_enzyme_id",
            Null::EnzymeIdNotAccession => "enzyme_id_not_accession",
            Null::KinaseNotInNetwork => "kinase_not_in_network",
            Null::NoSubstrateAccession => "no_substrate_accession",
            Null::SubstrateNotInNetwork => "substrate_not_in_network",
        }
    }
}

/// A kinase's place in a network.
#[derive(Debug, Clone, Copy)]
enum KinaseNode {
    Node(usize),
    NotInNetwork,
    NotAccession,
}

/// Counts of one network over the links written, per the module documentation.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct NetworkCounts {
    links: u64,
    null_raw: u64,
    null_dc: u64,
    null_by_reason: BTreeMap<&'static str, u64>,
    dc_null_isolated: u64,
    non_converged_links: u64,
    /// Distinct substrate accessions seen, and whether the network has them.
    substrates: BTreeMap<Accession, bool>,
    /// Set from the table when the counts are made (they do not depend on the links).
    kinases_present: usize,
    kinases_missing: usize,
    not_converged: usize,
}

impl NetworkCounts {
    /// Links counted for this network.
    pub fn links(&self) -> u64 {
        self.links
    }

    /// Distinct kinases that are nodes of the network.
    pub fn kinases_present(&self) -> usize {
        self.kinases_present
    }

    /// Distinct kinases that are not nodes of the network (their context is null).
    pub fn kinases_missing(&self) -> usize {
        self.kinases_missing
    }

    /// `(present, missing)` distinct substrate proteins seen among the links.
    pub fn substrates(&self) -> (usize, usize) {
        let present = self.substrates.values().filter(|&&p| p).count();
        (present, self.substrates.len() - present)
    }

    /// Links with a null raw context, by reason code, sorted.
    pub fn null_by_reason(&self) -> impl Iterator<Item = (&'static str, u64)> + '_ {
        self.null_by_reason.iter().map(|(k, v)| (*k, *v))
    }

    /// Walks that stopped at the iteration limit before the tolerance.
    pub fn not_converged(&self) -> usize {
        self.not_converged
    }

    /// Links whose source walk did not converge.
    pub fn links_non_converged_source(&self) -> u64 {
        self.non_converged_links
    }

    /// Links with a null raw context.
    pub fn null_raw(&self) -> u64 {
        self.null_raw
    }

    /// Links with a null degree-corrected context.
    pub fn null_dc(&self) -> u64 {
        self.null_dc
    }
}

/// Counts of a whole run: the links seen and the counts of each network that was given.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ContextCounts {
    links: u64,
    omnipath: Option<NetworkCounts>,
    string: Option<NetworkCounts>,
}

impl ContextCounts {
    /// Links seen.
    pub fn links(&self) -> u64 {
        self.links
    }

    /// Counts of the OmniPath network, `None` when it was omitted.
    pub fn omnipath(&self) -> Option<&NetworkCounts> {
        self.omnipath.as_ref()
    }

    /// Counts of the STRING network, `None` when it was omitted.
    pub fn string(&self) -> Option<&NetworkCounts> {
        self.string.as_ref()
    }
}

/// One network with its walks, ready to look links up.
struct ContextNetwork {
    net: Net,
    graph: Graph,
    pi: Vec<f64>,
    table: RwrTable,
    kinase_nodes: HashMap<String, KinaseNode>,
    threshold: Option<u32>,
    kinase_distinct: usize,
    kinase_present: usize,
    kinase_missing: usize,
    kinase_invalid: usize,
    kinase_without: usize,
    walk_seconds: f64,
}

struct Looked {
    raw: Option<f64>,
    dc: Option<f64>,
    why: Option<Null>,
    non_converged: bool,
}

impl ContextNetwork {
    fn lookup(&self, enzyme: Option<&str>, substrate: Option<&Accession>) -> Looked {
        let null = |why| Looked {
            raw: None,
            dc: None,
            why: Some(why),
            non_converged: false,
        };
        let Some(enzyme) = enzyme.map(str::trim).filter(|e| !e.is_empty()) else {
            return null(Null::NoEnzymeId);
        };
        let k = match self.kinase_nodes.get(enzyme) {
            Some(KinaseNode::Node(k)) => *k,
            Some(KinaseNode::NotAccession) => return null(Null::EnzymeIdNotAccession),
            Some(KinaseNode::NotInNetwork) | None => return null(Null::KinaseNotInNetwork),
        };
        let Some(substrate) = substrate else {
            return null(Null::NoSubstrateAccession);
        };
        let Some(s) = self.graph.index_of(substrate) else {
            return null(Null::SubstrateNotInNetwork);
        };
        let raw = self.table.get(k, s).map(|v| v.min(1.0));
        let dc = raw.and_then(|c| super::degree_corrected(c, self.pi[s]));
        let non_converged = self.table.convergence(k).is_some_and(|(_, ok, _)| !ok);
        Looked {
            raw,
            dc,
            why: None,
            non_converged,
        }
    }
}

/// The context of a run: the walks of the kinases in each network that was given.
pub struct ContextTable {
    params: RwrParams,
    omnipath: Option<ContextNetwork>,
    string: Option<ContextNetwork>,
}

impl std::fmt::Debug for ContextTable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ContextTable")
            .field("params", &self.params)
            .field("omnipath", &self.omnipath.is_some())
            .field("string", &self.string.is_some())
            .finish()
    }
}

/// What the licence of a network input is, for the manifest's `licences.inputs`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NetworkLicence {
    /// What the input is.
    pub name: String,
    /// Its licence as its source states it.
    pub licence: String,
    /// A note.
    pub note: Option<String>,
}

impl ContextTable {
    /// Read the networks that were given and walk from every kinase of `kinases` that is a node of each.
    ///
    /// `extra_known` are accessions that are not kinases but are known to be wanted (the sequence store's, or the sites'
    /// proteins): together with the kinases they are `StringOptions::known`, the only way a STRING id with several
    /// UniProt accessions is mapped (spec 5.2). The options must have passed [`ContextOptions::validate`].
    pub fn build(
        options: &ContextOptions,
        kinases: &KinaseSet,
        extra_known: &BTreeSet<Accession>,
        progress: &dyn Progress,
    ) -> Result<ContextTable, ContextError> {
        options.validate()?;
        let params = options.rwr.ok_or(ContextError::RwrMissing)?;
        let kinome: Vec<Accession> = kinases
            .ids()
            .filter_map(|s| Accession::parse(s).ok())
            .collect();
        let mut known: BTreeSet<Accession> = BTreeSet::new();
        let mut known_file: Option<(String, String)> = None;
        let known_source = match &options.string_known {
            Some(path) => {
                let t = crate::expression::ExpressionTable::read(path).map_err(|e| {
                    ContextError::KnownFile {
                        path: path.display().to_string(),
                        message: e.to_string(),
                    }
                })?;
                known.extend(t.iter().filter_map(|a| Accession::parse(a).ok()));
                known_file = Some((t.file().to_string(), t.sha256().to_string()));
                "the --string-known file and the kinome"
            }
            None => {
                known.extend(extra_known.iter().cloned());
                "the kinome and the accessions of the sequence file (or none given)"
            }
        };
        known.extend(kinome);
        let omnipath = match &options.omnipath {
            Some(dir) => {
                let graph = read_ptmweave_network(dir).map_err(|source| ContextError::Network {
                    network: "omnipath",
                    source,
                })?;
                Some(network(
                    Net::Omnipath,
                    graph,
                    None,
                    kinases,
                    &params,
                    progress,
                ))
            }
            None => None,
        };
        let string = match (&options.string_links, &options.string_aliases) {
            (Some(links), Some(aliases)) => {
                let opts = StringOptions {
                    threshold: options.string_threshold,
                    known: Some(known),
                    known_source: Some(known_source.to_string()),
                    known_file,
                    version: None,
                };
                let graph =
                    read_string(links, aliases, &opts).map_err(|source| ContextError::Network {
                        network: "string",
                        source,
                    })?;
                Some(network(
                    Net::String,
                    graph,
                    options.string_threshold,
                    kinases,
                    &params,
                    progress,
                ))
            }
            _ => None,
        };
        Ok(ContextTable {
            params,
            omnipath,
            string,
        })
    }

    /// The walk parameters.
    pub fn params(&self) -> &RwrParams {
        &self.params
    }

    /// Zeroed counts for a run on this table.
    pub fn counts(&self) -> ContextCounts {
        ContextCounts {
            links: 0,
            omnipath: self.omnipath.as_ref().map(fresh),
            string: self.string.as_ref().map(fresh),
        }
    }

    /// The four context values of one link, in [`CONTEXT_COLUMNS`] order, and count them in `counts`.
    pub fn link(
        &self,
        counts: &mut ContextCounts,
        enzyme: Option<&str>,
        substrate: Option<&Accession>,
    ) -> [Option<f64>; 4] {
        counts.links += 1;
        let mut out = [None; 4];
        if let (Some(net), Some(c)) = (&self.omnipath, counts.omnipath.as_mut()) {
            let v = net.lookup(enzyme, substrate);
            record(c, &v, substrate, net);
            out[0] = v.raw;
            out[1] = v.dc;
        }
        if let (Some(net), Some(c)) = (&self.string, counts.string.as_mut()) {
            let v = net.lookup(enzyme, substrate);
            record(c, &v, substrate, net);
            out[2] = v.raw;
            out[3] = v.dc;
        }
        out
    }

    /// The licences of the network inputs, for the manifest's `licences.inputs`, and whether any of them forbids
    /// redistribution.
    pub fn licences(&self) -> (Vec<NetworkLicence>, bool) {
        let mut out = Vec::new();
        let mut no_redistribution = false;
        for net in [&self.omnipath, &self.string].into_iter().flatten() {
            let p = net.graph.provenance();
            match net.net {
                Net::String => out.push(NetworkLicence {
                    name: format!(
                        "STRING {} links (network context)",
                        p.source_version.as_deref().unwrap_or("version unknown")
                    ),
                    licence: p.licence.clone().unwrap_or_default(),
                    note: Some(credit(net)),
                }),
                Net::Omnipath => {
                    let block: Option<Value> = p
                        .licences_json
                        .as_deref()
                        .and_then(|t| serde_json::from_str(t).ok());
                    no_redistribution |= block
                        .as_ref()
                        .and_then(|b| b.get("no_redistribution"))
                        .and_then(Value::as_bool)
                        == Some(true);
                    let names: Vec<String> = block
                        .as_ref()
                        .and_then(|b| b.get("licences"))
                        .and_then(Value::as_array)
                        .map(|a| {
                            a.iter()
                                .filter_map(|v| v.as_str().map(str::to_owned))
                                .collect()
                        })
                        .unwrap_or_default();
                    if names.is_empty() {
                        // The ptmweave manifest did not state a licence: say so, never invent one.
                        out.push(NetworkLicence {
                            name: "ptmweave network (OmniPath) (network context)".into(),
                            licence: "unknown".into(),
                            note: Some(
                                "the network's manifest.json states no licence; check the source licences of the network"
                                    .into(),
                            ),
                        });
                        no_redistribution = true;
                    }
                    for l in names {
                        out.push(NetworkLicence {
                            name: "ptmweave network (OmniPath) (network context)".into(),
                            licence: l,
                            note: Some(
                                "licences as stated by the network's own manifest; see context.networks.omnipath.licences_block"
                                    .into(),
                            ),
                        });
                    }
                }
            }
        }
        (out, no_redistribution)
    }

    /// Whether the licence of a network forbids redistribution (`licences.no_redistribution` of the manifest).
    pub fn no_redistribution(&self) -> bool {
        self.licences().1
    }

    /// The manifest's `context` block. `parent` is the record of the bundle this one was derived from
    /// (`ptmlink context`), `None` for a bundle that `ptmlink score` wrote.
    pub fn manifest_block(&self, counts: &ContextCounts, parent: Option<Value>) -> Value {
        let net = |n: &Option<ContextNetwork>, c: &Option<NetworkCounts>| match (n, c) {
            (Some(n), Some(c)) => network_value(n, c),
            _ => Value::Null,
        };
        json!({
            "rwr": {
                "restart": self.params.r(),
                "tol": self.params.tol(),
                "max_iter": self.params.max_iter(),
            },
            "degree_correction": DEGREE_CORRECTION,
            "networks": {
                "omnipath": net(&self.omnipath, &counts.omnipath),
                "string": net(&self.string, &counts.string),
            },
            "parent": parent.unwrap_or(Value::Null),
        })
    }

    /// Things worth telling the user about the networks: STRING ids with several accessions left unresolved (more than
    /// half of the ids that have a UniProt alias, ambiguous or with none of their accessions in the known set), which drops most of the network (docs/method.md says how to
    /// resolve them with a reviewed accession list).
    pub fn warnings(&self) -> Vec<String> {
        let mut out = Vec::new();
        if let Some(m) = self
            .string
            .as_ref()
            .and_then(|n| n.graph.report().mapping.as_ref())
        {
            let unresolved = m.ids_ambiguous + m.ids_not_in_known_set;
            if m.string_ids_with_uniprot_ac > 0 && unresolved * 2 > m.string_ids_with_uniprot_ac {
                out.push(format!(
                    "WARNING: STRING: {} of {} ids that have a UniProt alias have several accessions and none or more than one is in the known set, so they are left unmapped and their links are dropped ({} mapped); give --string-known FILE (Python: string_known=), a list of UniProt accessions such as the reviewed human proteome (docs/method.md, \"Resolving STRING ids\")",
                    unresolved, m.string_ids_with_uniprot_ac, m.ids_mapped
                ));
            }
        }
        out
    }

    /// Seconds spent reading the networks and walking, by network (`context_<network>`), for the manifest's timings.
    pub fn timings(&self) -> Vec<(String, f64)> {
        [&self.omnipath, &self.string]
            .into_iter()
            .flatten()
            .map(|n| (format!("context_{}", n.net.name()), n.walk_seconds))
            .collect()
    }
}

fn fresh(n: &ContextNetwork) -> NetworkCounts {
    NetworkCounts {
        kinases_present: n.kinase_present,
        kinases_missing: n.kinase_missing,
        not_converged: n.table.not_converged(),
        ..NetworkCounts::default()
    }
}

fn record(c: &mut NetworkCounts, v: &Looked, substrate: Option<&Accession>, net: &ContextNetwork) {
    c.links += 1;
    if let Some(s) = substrate {
        if !c.substrates.contains_key(s) {
            c.substrates
                .insert(s.clone(), net.graph.index_of(s).is_some());
        }
    }
    if let Some(why) = v.why {
        c.null_raw += 1;
        c.null_dc += 1;
        *c.null_by_reason.entry(why.code()).or_insert(0) += 1;
    } else if v.dc.is_none() {
        c.null_dc += 1;
        c.dc_null_isolated += 1;
    }
    if v.non_converged {
        c.non_converged_links += 1;
    }
}

fn network(
    net: Net,
    graph: Graph,
    threshold: Option<u32>,
    kinases: &KinaseSet,
    params: &RwrParams,
    progress: &dyn Progress,
) -> ContextNetwork {
    let started = Instant::now();
    let mut nodes: HashMap<String, KinaseNode> = HashMap::new();
    let (mut present, mut missing, mut invalid) = (0, 0, 0);
    for id in kinases.ids() {
        let node = match Accession::parse(id) {
            Err(_) => {
                invalid += 1;
                KinaseNode::NotAccession
            }
            Ok(a) => match graph.index_of(&a) {
                Some(i) => {
                    present += 1;
                    KinaseNode::Node(i)
                }
                None => {
                    missing += 1;
                    KinaseNode::NotInNetwork
                }
            },
        };
        nodes.insert(id.to_string(), node);
    }
    let mut sources: Vec<usize> = nodes
        .values()
        .filter_map(|n| match n {
            KinaseNode::Node(i) => Some(*i),
            _ => None,
        })
        .collect();
    sources.sort_unstable();
    sources.dedup();
    let table = rwr_many(&graph, &sources, params, progress);
    let pi = stationary_no_restart(&graph);
    ContextNetwork {
        net,
        graph,
        pi,
        table,
        kinase_nodes: nodes,
        threshold,
        kinase_distinct: kinases.ids.len(),
        kinase_present: present,
        kinase_missing: missing,
        kinase_invalid: invalid,
        kinase_without: kinases.without_accession,
        walk_seconds: started.elapsed().as_secs_f64(),
    }
}

fn reasons<K: AsRef<str>>(items: impl IntoIterator<Item = (K, usize)>) -> Value {
    let mut m = Map::new();
    for (k, n) in items {
        if n > 0 {
            m.insert(k.as_ref().to_string(), json!(n));
        }
    }
    Value::Object(m)
}

/// The credit and changes statement STRING asks for (CC BY 4.0: credit the source and indicate changes).
fn credit(n: &ContextNetwork) -> String {
    let p = n.graph.provenance();
    format!(
        "Contains data from STRING ({}, {}; https://string-db.org), used under {}. Changes made by ptmlink: {}",
        match p.kind {
            NetworkKind::String => "protein-protein links",
            _ => "network",
        },
        p.source_version.as_deref().unwrap_or("version unknown"),
        p.licence.as_deref().unwrap_or("its licence"),
        p.changes.join("; ")
    )
}

fn network_value(n: &ContextNetwork, c: &NetworkCounts) -> Value {
    let p = n.graph.provenance();
    let r = n.graph.report();
    let (sub_present, sub_missing) = c.substrates.values().fold(
        (0usize, 0usize),
        |(a, b), &has| {
            if has { (a + 1, b) } else { (a, b + 1) }
        },
    );
    let mapping = r.mapping.as_ref().map(|m| {
        json!({
            "alias_rows_read": m.alias_rows_read,
            "alias_rows_bad": m.alias_rows_bad,
            "alias_rows_uniprot_ac": m.alias_rows_uniprot_ac,
            "alias_rows_not_accession": m.alias_rows_not_accession,
            "string_ids_with_uniprot_ac": m.string_ids_with_uniprot_ac,
            "ids_mapped": m.ids_mapped,
            "ids_ambiguous": m.ids_ambiguous,
            "ids_not_in_known_set": m.ids_not_in_known_set,
            "ids_sharing_accession": m.ids_sharing_accession,
            "ids_single_accession": m.ids_single_accession,
            "ids_resolved_by_known": m.ids_resolved_by_known,
            "known_set": m.known_set.as_ref().map(|k| json!({
                "source": k.source, "size": k.size, "file": k.file, "sha256": k.sha256,
            })),
        })
    });
    let parameters: Map<String, Value> = p
        .parameters
        .iter()
        .map(|(k, v)| (k.clone(), json!(v)))
        .collect();
    let block: Value = p
        .licences_json
        .as_deref()
        .and_then(|t| serde_json::from_str(t).ok())
        .unwrap_or(Value::Null);
    json!({
        "kind": n.net.name(),
        "format": p.format,
        "source_version": p.source_version,
        "files": p.files.iter()
            .map(|f| json!({"role": f.role, "file": f.file, "sha256": f.sha256}))
            .collect::<Vec<_>>(),
        "licence": p.licence,
        "licence_url": p.licence_url,
        "licences_block": block,
        "changes": p.changes,
        "parameters": parameters,
        "weights": WEIGHTS_RULE,
        "threshold": n.threshold,
        "credit": (n.net == Net::String).then(|| credit(n)),
        "graph": {
            "rows_read": r.rows_read,
            "edges": r.edges,
            "nodes": r.nodes,
            "isolated_nodes": r.isolated_nodes,
            "duplicates_merged": r.duplicates_merged,
            "skipped": reasons(r.skipped.iter().map(|(k, v)| (k.as_str(), *v))),
            "adjusted": reasons(r.adjusted.iter().map(|(k, v)| (k.as_str(), *v))),
            "node_rows_read": r.node_rows_read,
            "node_skipped": reasons(r.node_skipped.iter().map(|(k, v)| (k.as_str(), *v))),
        },
        "mapping": mapping,
        "rwr": {
            "kinases_walked": n.table.sources().len(),
            "not_converged": n.table.not_converged(),
        },
        "counts": {
            "kinases": {
                "distinct": n.kinase_distinct,
                "present": n.kinase_present,
                "missing": n.kinase_missing,
                "invalid_accession": n.kinase_invalid,
                "without_accession": n.kinase_without,
            },
            "substrates": {
                "distinct": c.substrates.len(),
                "present": sub_present,
                "missing": sub_missing,
            },
            "links": c.links,
            "links_null_context": c.null_raw,
            "links_null_context_dc": c.null_dc,
            "null_by_reason": reasons(c.null_by_reason.iter().map(|(k, v)| (*k, *v as usize))),
            "dc_null_substrate_isolated": c.dc_null_isolated,
            "links_non_converged_source": c.non_converged_links,
        },
    })
}
