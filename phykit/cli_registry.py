"""Declarative registry for PhyKIT commands and aliases."""

from dataclasses import dataclass


# Map user-facing aliases (and a few long-form synonyms) to Phykit handler names.
ALIAS_TO_HANDLER: dict[str, str] = {
    # version
    "version": "version",
    "v": "version",
    # Alignment aliases
    "aln_len": "alignment_length",
    "al": "alignment_length",
    "aln_len_no_gaps": "alignment_length_no_gaps",
    "alng": "alignment_length_no_gaps",
    "aln_subsample": "alignment_subsample",
    "subsample": "alignment_subsample",
    "aln_entropy": "alignment_entropy",
    "entropy": "alignment_entropy",
    "aln_recoding": "alignment_recoding",
    "recode": "alignment_recoding",
    "outlier_taxa": "alignment_outlier_taxa",
    "aot": "alignment_outlier_taxa",
    "outlier_regions": "alignment_outlier_regions",
    "aor": "alignment_outlier_regions",
    "dtt": "dtt",
    "disparity_through_time": "dtt",
    "dstat": "dstatistic",
    "abba_baba": "dstatistic",
    "dfoil": "dfoil",
    "dfoil_test": "dfoil",
    "cs": "column_score",
    "comp_bias_per_site": "compositional_bias_per_site",
    "cbps": "compositional_bias_per_site",
    "evo_rate_per_site": "evolutionary_rate_per_site",
    "erps": "evolutionary_rate_per_site",
    "get_entry": "faidx",
    "ge": "faidx",
    "gc": "gc_content",
    "locus_metrics": "locus_metrics",
    "score_loci": "locus_metrics",
    "mask_aln": "mask_alignment",
    "mask": "mask_alignment",
    "plot_qc": "plot_alignment_qc",
    "paqc": "plot_alignment_qc",
    "occupancy_taxon": "occupancy_per_taxon",
    "occ_tax": "occupancy_per_taxon",
    "pairwise_id": "pairwise_identity",
    "pi": "pairwise_identity",
    "identity_matrix": "identity_matrix",
    "id_matrix": "identity_matrix",
    "seqid": "identity_matrix",
    "comp_taxon": "composition_per_taxon",
    "comp_tax": "composition_per_taxon",
    "codon_dnds": "codon_dnds",
    "dnds": "codon_dnds",
    "dn_ds": "codon_dnds",
    "kaks": "codon_dnds",
    "pis": "parsimony_informative_sites",
    "rel_comp_var": "rcv",
    "relative_composition_variability": "rcv",
    "relative_composition_variability_taxon": "rcvt",
    "rel_comp_var_taxon": "rcvt",
    "rename_fasta": "rename_fasta_entries",
    "sum_of_pairs_score": "sum_of_pairs_score",
    "sops": "sum_of_pairs_score",
    "sop": "sum_of_pairs_score",
    "phylo_path": "phylo_path",
    "ppath": "phylo_path",
    "phylopath": "phylo_path",
    "phylo_anova": "phylo_anova",
    "panova": "phylo_anova",
    "phylo_manova": "phylo_anova",
    "pmanova": "phylo_anova",
    "phylo_gwas": "phylo_gwas",
    "pgwas": "phylo_gwas",
    "vs": "variable_sites",
    # Tree aliases
    "topology_robustness": "topology_robustness",
    "topology_landscape": "topology_landscape",
    "topomap": "topology_landscape",
    "topology_autocorrelation": "topology_autocorrelation",
    "topo_ac": "topology_autocorrelation",
    "bss": "bipartition_support_stats",
    "blm": "branch_length_multiplier",
    "collapse": "collapse_branches",
    "cb": "collapse_branches",
    "chronogram": "chronogram",
    "chrono": "chronogram",
    "time_tree": "chronogram",
    "cover": "covarying_evolutionary_rates",
    "pcover": "projected_covarying_rates",
    "erc_scan": "episodic_rate_covariation",
    "consnet": "consensus_network",
    "splitnet": "consensus_network",
    "splits_network": "consensus_network",
    "consensus": "consensus_tree",
    "ctree": "consensus_tree",
    "degree_of_violation_of_a_molecular_clock": "dvmc",
    "evo_rate": "evolutionary_rate",
    "faiths_pd": "faiths_pd",
    "faith_pd": "faiths_pd",
    "fpd": "faiths_pd",
    "phylo_diversity": "faiths_pd",
    "clan_check": "hidden_paralogy_check",
    "ibs": "internal_branch_stats",
    "il": "internode_labeler",
    "lca_subtree": "last_common_ancestor_subtree",
    "long_branch_score": "lb_score",
    "lbs": "lb_score",
    "is_monophyletic": "monophyly_check",
    "nni": "nearest_neighbor_interchange",
    "pd": "patristic_distances",
    "phylo_signal": "phylogenetic_signal",
    "ps": "phylogenetic_signal",
    "phylo_ordination": "phylogenetic_ordination",
    "ordination": "phylogenetic_ordination",
    "ord": "phylogenetic_ordination",
    "phylo_pca": "phylogenetic_ordination",
    "phyl_pca": "phylogenetic_ordination",
    "ppca": "phylogenetic_ordination",
    "phylo_dimreduce": "phylogenetic_ordination",
    "dimreduce": "phylogenetic_ordination",
    "pdr": "phylogenetic_ordination",
    "pheatmap": "phylo_heatmap",
    "ph": "phylo_heatmap",
    "phylomorpho": "phylomorphospace",
    "phmo": "phylomorphospace",
    "phylo_regression": "phylogenetic_regression",
    "pgls": "phylogenetic_regression",
    "phylo_glm": "phylogenetic_glm",
    "pglm": "phylogenetic_glm",
    "phylo_logistic": "phylo_logistic",
    "phylo_logreg": "phylo_logistic",
    "plogreg": "phylo_logistic",
    "parsimony": "parsimony_score",
    "pars": "parsimony_score",
    "charmap": "character_map",
    "synapomorphy_map": "character_map",
    "pic": "independent_contrasts",
    "phylo_contrasts": "independent_contrasts",
    "asr": "ancestral_state_reconstruction",
    "anc_recon": "ancestral_state_reconstruction",
    "conc_asr": "concordance_asr",
    "casr": "concordance_asr",
    "simmap": "stochastic_character_map",
    "scm": "stochastic_character_map",
    "simmap_summary": "simmap_summary",
    "smsummary": "simmap_summary",
    "describe_simmap": "simmap_summary",
    "contmap": "cont_map",
    "cmap": "cont_map",
    "densitymap": "density_map",
    "dmap": "density_map",
    "traitgram": "phenogram",
    "tg": "phenogram",
    "tanglegram": "cophylo",
    "tangle": "cophylo",
    "brownie": "rate_heterogeneity",
    "rh": "rate_heterogeneity",
    "fitcontinuous": "fit_continuous",
    "fc": "fit_continuous",
    "fitdiscrete": "fit_discrete",
    "fd": "fit_discrete",
    "ouwie": "ouwie",
    "fit_ouwie": "ouwie",
    "multi_regime_ou": "ouwie",
    "ou_shift_detection": "ou_shift_detection",
    "ou_shifts": "ou_shift_detection",
    "l1ou": "ou_shift_detection",
    "detect_shifts": "ou_shift_detection",
    "neighbor_net": "neighbor_net",
    "nnet": "neighbor_net",
    "quartet_net": "quartet_network",
    "qnet": "quartet_network",
    "nanuq": "quartet_network",
    "qpie": "quartet_pie",
    "quartet_pie_chart": "quartet_pie",
    "ltt": "ltt",
    "gamma_stat": "ltt",
    "gamma": "ltt",
    "netsig": "network_signal",
    "net_signal": "network_signal",
    "rrt": "relative_rate_test",
    "tajima_rrt": "relative_rate_test",
    "polyt_test": "polytomy_test",
    "ptt": "polytomy_test",
    "polyt": "polytomy_test",
    "print": "print_tree",
    "pt": "print_tree",
    "prune": "prune_tree",
    "rename_tree": "rename_tree_tips",
    "rename_tips": "rename_tree_tips",
    "kuhner_felsenstein_distance": "kf_distance",
    "kf_dist": "kf_distance",
    "kf": "kf_distance",
    "robinson_foulds_distance": "rf_distance",
    "rf_dist": "rf_distance",
    "rf": "rf_distance",
    "root": "root_tree",
    "rt": "root_tree",
    "spurious_seq": "spurious_sequence",
    "ss": "spurious_sequence",
    "spr": "subtree_prune_regraft",
    "subtree_prune_regraft": "subtree_prune_regraft",
    "tbs": "terminal_branch_stats",
    "labels": "tip_labels",
    "tree_labels": "tip_labels",
    "tl": "tip_labels",
    "t2t_dist": "tip_to_tip_distance",
    "t2t": "tip_to_tip_distance",
    "t2t_node_dist": "tip_to_tip_node_distance",
    "t2t_nd": "tip_to_tip_node_distance",
    "tree_len": "total_tree_length",
    "tness": "treeness",
    # Alignment- and tree-based aliases
    "sat": "saturation",
    "threshold": "threshold_model",
    "thresh": "threshold_model",
    "threshbayes": "threshold_model",
    "thresh_bayes": "threshold_model",
    "toverr": "treeness_over_rcv",
    "tor": "treeness_over_rcv",
    "etm": "evo_tempo_map",
    "disc_asym": "discordance_asymmetry",
    "da": "discordance_asymmetry",
    "hybrid": "hybridization",
    "reticulation": "hybridization",
    "spec_disc": "spectral_discordance",
    "sd": "spectral_discordance",
    "impute": "phylo_impute",
    "phylo_imp": "phylo_impute",
    "trait_correlation": "trait_correlation",
    "trait_corr": "trait_correlation",
    "phylo_corr": "trait_correlation",
    "trait_rate_map": "trait_rate_map",
    "rate_map": "trait_rate_map",
    "branch_rates": "trait_rate_map",
    "tree_space": "tree_space",
    "tspace": "tree_space",
    "tree_landscape": "tree_space",
    "transfer_annotations": "transfer_annotations",
    "transfer_annot": "transfer_annotations",
    "annotate_tree": "transfer_annotations",
    "tgroups": "taxon_groups",
    "shared_taxa": "taxon_groups",
    "occupancy_filter": "occupancy_filter",
    "occ_filter": "occupancy_filter",
    "filter_occupancy": "occupancy_filter",
    # Helper aliases
    "create_concat": "create_concatenation_matrix",
    "cc": "create_concatenation_matrix",
    "pal2nal": "thread_dna",
    "p2n": "thread_dna",
}


# Most canonical command names are also handler names. These five retain their
# established descriptive command names while dispatching to legacy handlers.
_CANONICAL_NAME_BY_HANDLER = {
    "dvmc": "degree_of_violation_of_a_molecular_clock",
    "lb_score": "long_branch_score",
    "rcv": "relative_composition_variability",
    "rcvt": "relative_composition_variability_taxon",
    "rf_distance": "robinson_foulds_distance",
}


@dataclass(frozen=True)
class CommandIdentity:
    """Stable public identity for one command implementation."""

    canonical: str
    handler: str
    aliases: tuple[str, ...]

    @property
    def entry_points(self) -> tuple[str, ...]:
        """Return every standalone ``pk_*`` executable for the command."""

        return tuple(f"pk_{name}" for name in (self.canonical, *self.aliases))


def _build_command_identities() -> tuple[CommandIdentity, ...]:
    handlers = sorted(set(ALIAS_TO_HANDLER.values()))
    identities = []
    for handler in handlers:
        canonical = _CANONICAL_NAME_BY_HANDLER.get(handler, handler)
        public_names = {
            name for name, mapped_handler in ALIAS_TO_HANDLER.items()
            if mapped_handler == handler
        }
        public_names.add(handler)
        public_names.discard(canonical)
        identities.append(
            CommandIdentity(
                canonical=canonical,
                handler=handler,
                aliases=tuple(sorted(public_names)),
            )
        )
    return tuple(identities)


COMMAND_IDENTITIES = _build_command_identities()

# Complete command surface used by packaging and documentation. Keep
# ALIAS_TO_HANDLER as the dispatch-only compatibility mapping.
PUBLIC_COMMAND_TO_HANDLER = {
    name: identity.handler
    for identity in COMMAND_IDENTITIES
    for name in (identity.canonical, *identity.aliases)
}
