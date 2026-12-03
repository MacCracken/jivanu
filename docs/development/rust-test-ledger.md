# Rust-test ledger

> **Generated** by `python3 -I -B scripts/rust_test_ledger.py .`; `--check` gates it (port plan §6). Every test
> of the frozen Rust spec (`rust-old/`, jivanu 1.1.0) ports to a Cyrius test whose doc comment names it
> (`# rust <file>: <test>`), at its module's milestone. Nothing is deferred: a test not ported yet is one whose
> milestone hasn't come. The golden corpus (`tests/golden/`) checks every ported function on its grid besides.
> Outside it: lib.rs's doc test, ported in `tests/growth.tcyr` (`doc_example`, M2 part 1a), and
> `examples/basic.rs`, ported at M8 as `docs/examples/basic.cyr`, its output gated against `basic.expected`.

**393 Rust tests:** 281 ported; 57 at M5, 17 at M6, 38 at M7.

| Rust file | Tests | Ported | Due, unported | Later (milestone) |
|---|---:|---:|---:|---|
| `src/biofilm.rs` | 8 | 8 | 0 | — |
| `src/bridge.rs` | 37 | 0 | 0 | 37 (M7) |
| `src/epidemiology.rs` | 31 | 31 | 0 | — |
| `src/error.rs` | 7 | 7 | 0 | — |
| `src/genetics.rs` | 59 | 59 | 0 | — |
| `src/growth.rs` | 64 | 64 | 0 | — |
| `src/lp.rs` | 7 | 7 | 0 | — |
| `src/metabolism.rs` | 52 | 52 | 0 | — |
| `src/pharmacokinetics.rs` | 29 | 0 | 0 | 29 (M5) |
| `src/resistance.rs` | 21 | 0 | 0 | 21 (M5) |
| `src/rng.rs` | 7 | 7 | 0 | — |
| `src/stochastic.rs` | 17 | 0 | 0 | 17 (M6) |
| `src/taxonomy.rs` | 14 | 14 | 0 | — |
| `tests/integration.rs` | 22 | 18 | 0 | 4 (M5) |
| `tests/validation.rs` | 18 | 14 | 0 | 3 (M5), 1 (M7) |
| **Total** | **393** | **281** | **0** | |

## Where each is ported

| Rust test | Cyrius test |
|---|---|
| `src/biofilm.rs` `test_attachment_rate_high_energy` | `tests/biofilm.tcyr` `test_attachment_rate_high_energy` |
| `src/biofilm.rs` `test_attachment_rate_high_flow` | `tests/biofilm.tcyr` `test_attachment_rate_high_flow` |
| `src/biofilm.rs` `test_biofilm_stage_ordering` | `tests/biofilm.tcyr` `test_biofilm_stage_ordering` |
| `src/biofilm.rs` `test_biofilm_stage_serde_roundtrip` | `tests/biofilm.tcyr` `test_biofilm_stage_serde_roundtrip` |
| `src/biofilm.rs` `test_diffusion` | `tests/biofilm.tcyr` `test_diffusion` |
| `src/biofilm.rs` `test_quorum_sensing_above` | `tests/biofilm.tcyr` `test_quorum_sensing_above` |
| `src/biofilm.rs` `test_quorum_sensing_at_threshold` | `tests/biofilm.tcyr` `test_quorum_sensing_at_threshold` |
| `src/biofilm.rs` `test_quorum_sensing_below` | `tests/biofilm.tcyr` `test_quorum_sensing_below` |
| `src/epidemiology.rs` `test_case_fatality_rate` | `tests/epidemiology.tcyr` `test_case_fatality_rate` |
| `src/epidemiology.rs` `test_case_fatality_rate_deaths_exceed_cases` | `tests/epidemiology.tcyr` `test_case_fatality_rate_deaths_exceed_cases` |
| `src/epidemiology.rs` `test_case_fatality_rate_zero_cases` | `tests/epidemiology.tcyr` `test_case_fatality_rate_zero_cases` |
| `src/epidemiology.rs` `test_critical_vaccination_coverage` | `tests/epidemiology.tcyr` `test_critical_vaccination_coverage` |
| `src/epidemiology.rs` `test_critical_vaccination_r0_lt_1` | `tests/epidemiology.tcyr` `test_critical_vaccination_r0_lt_1` |
| `src/epidemiology.rs` `test_effective_r` | `tests/epidemiology.tcyr` `test_effective_r` |
| `src/epidemiology.rs` `test_effective_r_full_coverage` | `tests/epidemiology.tcyr` `test_effective_r_full_coverage` |
| `src/epidemiology.rs` `test_effective_r_invalid_coverage` | `tests/epidemiology.tcyr` `test_effective_r_invalid_coverage` |
| `src/epidemiology.rs` `test_herd_immunity_r0_2_5` | `tests/epidemiology.tcyr` `test_herd_immunity_r0_2_5` |
| `src/epidemiology.rs` `test_herd_immunity_r0_3` | `tests/epidemiology.tcyr` `test_herd_immunity_r0_3` |
| `src/epidemiology.rs` `test_r_naught` | `tests/epidemiology.tcyr` `test_r_naught` |
| `src/epidemiology.rs` `test_seir_params_serde_roundtrip` | `tests/epidemiology.tcyr` `test_seir_params_serde_roundtrip` |
| `src/epidemiology.rs` `test_seir_state_serde_roundtrip` | `tests/epidemiology.tcyr` `test_seir_state_serde_roundtrip` |
| `src/epidemiology.rs` `test_seir_step` | `tests/epidemiology.tcyr` `test_seir_step` |
| `src/epidemiology.rs` `test_seir_trajectory_conservation` | `tests/epidemiology.tcyr` `test_seir_trajectory_conservation` |
| `src/epidemiology.rs` `test_seir_trajectory_length` | `tests/epidemiology.tcyr` `test_seir_trajectory_length` |
| `src/epidemiology.rs` `test_seir_trajectory_starts_at_initial` | `tests/epidemiology.tcyr` `test_seir_trajectory_starts_at_initial` |
| `src/epidemiology.rs` `test_sir_conservation` | `tests/epidemiology.tcyr` `test_sir_conservation` |
| `src/epidemiology.rs` `test_sir_declining_r0_lt_1` | `tests/epidemiology.tcyr` `test_sir_declining_r0_lt_1` |
| `src/epidemiology.rs` `test_sir_final_size_relation` | `tests/epidemiology.tcyr` `test_sir_final_size_relation` |
| `src/epidemiology.rs` `test_sir_state_serde_roundtrip` | `tests/epidemiology.tcyr` `test_sir_state_serde_roundtrip` |
| `src/epidemiology.rs` `test_sir_trajectory` | `tests/epidemiology.tcyr` `test_sir_trajectory` |
| `src/epidemiology.rs` `test_sir_trajectory_conservation_tight` | `tests/epidemiology.tcyr` `test_sir_trajectory_conservation_tight` |
| `src/epidemiology.rs` `test_sirs_conservation` | `tests/epidemiology.tcyr` `test_sirs_conservation` |
| `src/epidemiology.rs` `test_sirs_delta_zero_is_sir` | `tests/epidemiology.tcyr` `test_sirs_delta_zero_is_sir` |
| `src/epidemiology.rs` `test_sirs_params_serde_roundtrip` | `tests/epidemiology.tcyr` `test_sirs_params_serde_roundtrip` |
| `src/epidemiology.rs` `test_sirs_state_serde_roundtrip` | `tests/epidemiology.tcyr` `test_sirs_state_serde_roundtrip` |
| `src/epidemiology.rs` `test_sirs_vaccination` | `tests/epidemiology.tcyr` `test_sirs_vaccination` |
| `src/epidemiology.rs` `test_sirs_waning_immunity` | `tests/epidemiology.tcyr` `test_sirs_waning_immunity` |
| `src/epidemiology.rs` `test_trajectories_zero_steps_return_initial_state` | `tests/epidemiology.tcyr` `test_trajectories_zero_steps_return_initial_state` |
| `src/epidemiology.rs` `test_trajectory_absurd_steps_is_error` | `tests/epidemiology.tcyr` `test_trajectory_absurd_steps_is_error` |
| `src/error.rs` `test_all_variants_serde_roundtrip` | `tests/error.tcyr` `test_all_variants_serde_roundtrip` |
| `src/error.rs` `test_error_display` | `tests/error.tcyr` `test_error_display` |
| `src/error.rs` `test_error_serde_roundtrip` | `tests/error.tcyr` `test_error_serde_roundtrip` |
| `src/error.rs` `test_trajectory_capacity` | `tests/error.tcyr` `test_trajectory_capacity` |
| `src/error.rs` `test_validate_finite` | `tests/error.tcyr` `test_validate_finite` |
| `src/error.rs` `test_validate_non_negative` | `tests/error.tcyr` `test_validate_non_negative` |
| `src/error.rs` `test_validate_positive` | `tests/error.tcyr` `test_validate_positive` |
| `src/genetics.rs` `test_all_64_codons_covered` | `tests/genetics.tcyr` `test_all_64_codons_covered` |
| `src/genetics.rs` `test_amino_acid_charge_classes` | `tests/genetics.tcyr` `test_amino_acid_charge_classes` |
| `src/genetics.rs` `test_amino_acid_count` | `tests/genetics.tcyr` `test_amino_acid_count` |
| `src/genetics.rs` `test_amino_acid_from_one_letter_case_insensitive` | `tests/genetics.tcyr` `test_amino_acid_from_one_letter_case_insensitive` |
| `src/genetics.rs` `test_amino_acid_from_one_letter_invalid` | `tests/genetics.tcyr` `test_amino_acid_from_one_letter_invalid` |
| `src/genetics.rs` `test_amino_acid_from_one_letter_roundtrip` | `tests/genetics.tcyr` `test_amino_acid_from_one_letter_roundtrip` |
| `src/genetics.rs` `test_amino_acid_full_name` | `tests/genetics.tcyr` `test_amino_acid_full_name` |
| `src/genetics.rs` `test_amino_acid_molecular_weight_known_values` | `tests/genetics.tcyr` `test_amino_acid_molecular_weight_known_values` |
| `src/genetics.rs` `test_amino_acid_one_letter_codes` | `tests/genetics.tcyr` `test_amino_acid_one_letter_codes` |
| `src/genetics.rs` `test_amino_acid_ordering` | `tests/genetics.tcyr` `test_amino_acid_ordering` |
| `src/genetics.rs` `test_amino_acid_serde_roundtrip_all` | `tests/genetics.tcyr` `test_amino_acid_serde_roundtrip_all` |
| `src/genetics.rs` `test_amino_acid_three_letter_codes` | `tests/genetics.tcyr` `test_amino_acid_three_letter_codes` |
| `src/genetics.rs` `test_charge_class_serde_roundtrip` | `tests/genetics.tcyr` `test_charge_class_serde_roundtrip` |
| `src/genetics.rs` `test_codon_degeneracy_known_values` | `tests/genetics.tcyr` `test_codon_degeneracy_known_values` |
| `src/genetics.rs` `test_codon_degeneracy_sums_to_64` | `tests/genetics.tcyr` `test_codon_degeneracy_sums_to_64` |
| `src/genetics.rs` `test_gc_content_all_at` | `tests/genetics.tcyr` `test_gc_content_all_at` |
| `src/genetics.rs` `test_gc_content_all_gc` | `tests/genetics.tcyr` `test_gc_content_all_gc` |
| `src/genetics.rs` `test_gc_content_balanced` | `tests/genetics.tcyr` `test_gc_content_balanced` |
| `src/genetics.rs` `test_gc_content_empty` | `tests/genetics.tcyr` `test_gc_content_empty` |
| `src/genetics.rs` `test_gc_content_invalid` | `tests/genetics.tcyr` `test_gc_content_invalid` |
| `src/genetics.rs` `test_gc_content_reports_offending_char` | `tests/genetics.tcyr` `test_gc_content_reports_offending_char` |
| `src/genetics.rs` `test_gene_transfer_serde_roundtrip` | `tests/genetics.tcyr` `test_gene_transfer_serde_roundtrip` |
| `src/genetics.rs` `test_hardy_weinberg_invalid_p` | `tests/genetics.tcyr` `test_hardy_weinberg_invalid_p` |
| `src/genetics.rs` `test_hardy_weinberg_p06` | `tests/genetics.tcyr` `test_hardy_weinberg_p06` |
| `src/genetics.rs` `test_hardy_weinberg_sum_to_one` | `tests/genetics.tcyr` `test_hardy_weinberg_sum_to_one` |
| `src/genetics.rs` `test_hydrophobicity_extremes` | `tests/genetics.tcyr` `test_hydrophobicity_extremes` |
| `src/genetics.rs` `test_hydrophobicity_scale_range` | `tests/genetics.tcyr` `test_hydrophobicity_scale_range` |
| `src/genetics.rs` `test_isoelectric_point_known_values` | `tests/genetics.tcyr` `test_isoelectric_point_known_values` |
| `src/genetics.rs` `test_mutation_rate` | `tests/genetics.tcyr` `test_mutation_rate` |
| `src/genetics.rs` `test_mutation_rate_zero_bases` | `tests/genetics.tcyr` `test_mutation_rate_zero_bases` |
| `src/genetics.rs` `test_protein_molecular_weight_dipeptide` | `tests/genetics.tcyr` `test_protein_molecular_weight_dipeptide` |
| `src/genetics.rs` `test_protein_molecular_weight_empty` | `tests/genetics.tcyr` `test_protein_molecular_weight_empty` |
| `src/genetics.rs` `test_protein_molecular_weight_ignores_stop` | `tests/genetics.tcyr` `test_protein_molecular_weight_ignores_stop` |
| `src/genetics.rs` `test_protein_molecular_weight_invalid` | `tests/genetics.tcyr` `test_protein_molecular_weight_invalid` |
| `src/genetics.rs` `test_protein_molecular_weight_single_aa` | `tests/genetics.tcyr` `test_protein_molecular_weight_single_aa` |
| `src/genetics.rs` `test_reverse_complement_case_insensitive` | `tests/genetics.tcyr` `test_reverse_complement_case_insensitive` |
| `src/genetics.rs` `test_reverse_complement_invalid` | `tests/genetics.tcyr` `test_reverse_complement_invalid` |
| `src/genetics.rs` `test_reverse_complement_palindrome` | `tests/genetics.tcyr` `test_reverse_complement_palindrome` |
| `src/genetics.rs` `test_reverse_complement_reports_offending_char` | `tests/genetics.tcyr` `test_reverse_complement_reports_offending_char` |
| `src/genetics.rs` `test_reverse_complement_simple` | `tests/genetics.tcyr` `test_reverse_complement_simple` |
| `src/genetics.rs` `test_selection_coefficient_beneficial` | `tests/genetics.tcyr` `test_selection_coefficient_beneficial` |
| `src/genetics.rs` `test_selection_coefficient_neutral` | `tests/genetics.tcyr` `test_selection_coefficient_neutral` |
| `src/genetics.rs` `test_translate_codon_backwards_compat` | `tests/genetics.tcyr` `test_translate_codon_backwards_compat` |
| `src/genetics.rs` `test_translate_codon_invalid` | `tests/genetics.tcyr` `test_translate_codon_invalid` |
| `src/genetics.rs` `test_translate_codon_met` | `tests/genetics.tcyr` `test_translate_codon_met` |
| `src/genetics.rs` `test_translate_codon_stop` | `tests/genetics.tcyr` `test_translate_codon_stop` |
| `src/genetics.rs` `test_translate_codon_to_aa` | `tests/genetics.tcyr` `test_translate_codon_to_aa` |
| `src/genetics.rs` `test_translate_codon_to_aa_case_insensitive` | `tests/genetics.tcyr` `test_translate_codon_to_aa_case_insensitive` |
| `src/genetics.rs` `test_translate_codon_to_aa_invalid` | `tests/genetics.tcyr` `test_translate_codon_to_aa_invalid` |
| `src/genetics.rs` `test_translate_codon_wrong_length` | `tests/genetics.tcyr` `test_translate_codon_wrong_length` |
| `src/genetics.rs` `test_translate_orf_case_insensitive_and_partial_codon` | `tests/genetics.tcyr` `test_translate_orf_case_insensitive_and_partial_codon` |
| `src/genetics.rs` `test_translate_orf_empty` | `tests/genetics.tcyr` `test_translate_orf_empty` |
| `src/genetics.rs` `test_translate_orf_invalid` | `tests/genetics.tcyr` `test_translate_orf_invalid` |
| `src/genetics.rs` `test_translate_orf_met_only` | `tests/genetics.tcyr` `test_translate_orf_met_only` |
| `src/genetics.rs` `test_translate_orf_no_stop` | `tests/genetics.tcyr` `test_translate_orf_no_stop` |
| `src/genetics.rs` `test_translate_orf_non_ascii_is_error_not_panic` | `tests/genetics.tcyr` `test_translate_orf_non_ascii_is_error_not_panic` |
| `src/genetics.rs` `test_translate_orf_partial_codon_ignored` | `tests/genetics.tcyr` `test_translate_orf_partial_codon_ignored` |
| `src/genetics.rs` `test_translate_orf_to_protein_mw_pipeline` | `tests/genetics.tcyr` `test_translate_orf_to_protein_mw_pipeline` |
| `src/genetics.rs` `test_translate_orf_with_stop` | `tests/genetics.tcyr` `test_translate_orf_with_stop` |
| `src/growth.rs` `test_apparent_yield_no_maintenance` | `tests/growth.tcyr` `test_apparent_yield_no_maintenance` |
| `src/growth.rs` `test_apparent_yield_with_maintenance` | `tests/growth.tcyr` `test_apparent_yield_with_maintenance` |
| `src/growth.rs` `test_baranyi_roberts_after_lag` | `tests/growth.tcyr` `test_baranyi_roberts_after_lag` |
| `src/growth.rs` `test_baranyi_roberts_approaches_nmax` | `tests/growth.tcyr` `test_baranyi_roberts_approaches_nmax` |
| `src/growth.rs` `test_baranyi_roberts_lag_phase` | `tests/growth.tcyr` `test_baranyi_roberts_lag_phase` |
| `src/growth.rs` `test_cardinal_ph_at_extremes` | `tests/growth.tcyr` `test_cardinal_ph_at_extremes` |
| `src/growth.rs` `test_cardinal_ph_at_optimum` | `tests/growth.tcyr` `test_cardinal_ph_at_optimum` |
| `src/growth.rs` `test_cardinal_ph_bad_order` | `tests/growth.tcyr` `test_cardinal_ph_bad_order` |
| `src/growth.rs` `test_cardinal_temperature_at_extremes` | `tests/growth.tcyr` `test_cardinal_temperature_at_extremes` |
| `src/growth.rs` `test_cardinal_temperature_at_optimum` | `tests/growth.tcyr` `test_cardinal_temperature_at_optimum` |
| `src/growth.rs` `test_cardinal_temperature_bad_order` | `tests/growth.tcyr` `test_cardinal_temperature_bad_order` |
| `src/growth.rs` `test_chemostat_steady_state` | `tests/growth.tcyr` `test_chemostat_steady_state` |
| `src/growth.rs` `test_chemostat_washout` | `tests/growth.tcyr` `test_chemostat_washout` |
| `src/growth.rs` `test_competition_exclusion_long_run` | `tests/growth.tcyr` `test_competition_exclusion_long_run` |
| `src/growth.rs` `test_competition_outcome_coexistence` | `tests/growth.tcyr` `test_competition_outcome_coexistence` |
| `src/growth.rs` `test_competition_outcome_serde_roundtrip` | `tests/growth.tcyr` `test_competition_outcome_serde_roundtrip` |
| `src/growth.rs` `test_competition_outcome_strain1_wins` | `tests/growth.tcyr` `test_competition_outcome_strain1_wins` |
| `src/growth.rs` `test_competition_outcome_strain2_wins` | `tests/growth.tcyr` `test_competition_outcome_strain2_wins` |
| `src/growth.rs` `test_competition_outcome_unstable` | `tests/growth.tcyr` `test_competition_outcome_unstable` |
| `src/growth.rs` `test_competition_params_serde_roundtrip` | `tests/growth.tcyr` `test_competition_params_serde_roundtrip` |
| `src/growth.rs` `test_competition_step_at_capacity` | `tests/growth.tcyr` `test_competition_step_at_capacity` |
| `src/growth.rs` `test_competition_step_populations_grow` | `tests/growth.tcyr` `test_competition_step_populations_grow` |
| `src/growth.rs` `test_cross_feeding_no_producer` | `tests/growth.tcyr` `test_cross_feeding_no_producer` |
| `src/growth.rs` `test_cross_feeding_with_producer` | `tests/growth.tcyr` `test_cross_feeding_with_producer` |
| `src/growth.rs` `test_doubling_time` | `tests/growth.tcyr` `test_doubling_time` |
| `src/growth.rs` `test_doubling_time_at_rate_0_693` | `tests/growth.tcyr` `test_doubling_time_at_rate_0_693` |
| `src/growth.rs` `test_exponential_growth_doubling` | `tests/growth.tcyr` `test_exponential_growth_doubling` |
| `src/growth.rs` `test_exponential_growth_t0` | `tests/growth.tcyr` `test_exponential_growth_t0` |
| `src/growth.rs` `test_gillespie_different_seeds_differ` | `tests/growth.tcyr` `test_gillespie_different_seeds_differ` |
| `src/growth.rs` `test_gillespie_event_serde_roundtrip` | `tests/growth.tcyr` `test_gillespie_event_serde_roundtrip` |
| `src/growth.rs` `test_gillespie_extinction` | `tests/growth.tcyr` `test_gillespie_extinction` |
| `src/growth.rs` `test_gillespie_pure_birth` | `tests/growth.tcyr` `test_gillespie_pure_birth` |
| `src/growth.rs` `test_gillespie_pure_death` | `tests/growth.tcyr` `test_gillespie_pure_death` |
| `src/growth.rs` `test_gillespie_reproducible` | `tests/growth.tcyr` `test_gillespie_reproducible` |
| `src/growth.rs` `test_gillespie_time_monotonic` | `tests/growth.tcyr` `test_gillespie_time_monotonic` |
| `src/growth.rs` `test_gillespie_zero_population` | `tests/growth.tcyr` `test_gillespie_zero_population` |
| `src/growth.rs` `test_gompertz_approaches_nmax` | `tests/growth.tcyr` `test_gompertz_approaches_nmax` |
| `src/growth.rs` `test_gompertz_at_t0` | `tests/growth.tcyr` `test_gompertz_at_t0` |
| `src/growth.rs` `test_gompertz_grows` | `tests/growth.tcyr` `test_gompertz_grows` |
| `src/growth.rs` `test_gompertz_requires_n_max_above_n0` | `tests/growth.tcyr` `test_gompertz_requires_n_max_above_n0` |
| `src/growth.rs` `test_gompertz_zwietering_inflection` | `tests/growth.tcyr` `test_gompertz_zwietering_inflection` |
| `src/growth.rs` `test_growth_phase_ordering` | `tests/growth.tcyr` `test_growth_phase_ordering` |
| `src/growth.rs` `test_growth_phase_serde_roundtrip` | `tests/growth.tcyr` `test_growth_phase_serde_roundtrip` |
| `src/growth.rs` `test_logistic_growth_approaches_capacity` | `tests/growth.tcyr` `test_logistic_growth_approaches_capacity` |
| `src/growth.rs` `test_logistic_growth_at_t0` | `tests/growth.tcyr` `test_logistic_growth_at_t0` |
| `src/growth.rs` `test_maintenance_substrate_rate` | `tests/growth.tcyr` `test_maintenance_substrate_rate` |
| `src/growth.rs` `test_maintenance_zero_growth` | `tests/growth.tcyr` `test_maintenance_zero_growth` |
| `src/growth.rs` `test_monod_at_half_saturation` | `tests/growth.tcyr` `test_monod_at_half_saturation` |
| `src/growth.rs` `test_monod_at_high_substrate` | `tests/growth.tcyr` `test_monod_at_high_substrate` |
| `src/growth.rs` `test_monod_at_zero_substrate` | `tests/growth.tcyr` `test_monod_at_zero_substrate` |
| `src/growth.rs` `test_multi_species_chemostat` | `tests/growth.tcyr` `test_multi_species_chemostat` |
| `src/growth.rs` `test_multi_species_chemostat_empty` | `tests/growth.tcyr` `test_multi_species_chemostat_empty` |
| `src/growth.rs` `test_n_strain_alpha_row_mismatch` | `tests/growth.tcyr` `test_n_strain_alpha_row_mismatch` |
| `src/growth.rs` `test_n_strain_converges_to_carrying_capacity` | `tests/growth.tcyr` `test_n_strain_converges_to_carrying_capacity` |
| `src/growth.rs` `test_n_strain_dimension_mismatch` | `tests/growth.tcyr` `test_n_strain_dimension_mismatch` |
| `src/growth.rs` `test_n_strain_matches_two_strain` | `tests/growth.tcyr` `test_n_strain_matches_two_strain` |
| `src/growth.rs` `test_n_strain_single_species_logistic` | `tests/growth.tcyr` `test_n_strain_single_species_logistic` |
| `src/growth.rs` `test_n_strain_three_species` | `tests/growth.tcyr` `test_n_strain_three_species` |
| `src/growth.rs` `test_r_star_winner` | `tests/growth.tcyr` `test_r_star_winner` |
| `src/growth.rs` `test_ratkowsky_above_tmin` | `tests/growth.tcyr` `test_ratkowsky_above_tmin` |
| `src/growth.rs` `test_ratkowsky_below_tmin` | `tests/growth.tcyr` `test_ratkowsky_below_tmin` |
| `src/growth.rs` `test_tilman_r_star` | `tests/growth.tcyr` `test_tilman_r_star` |
| `src/growth.rs` `test_tilman_r_star_washout` | `tests/growth.tcyr` `test_tilman_r_star_washout` |
| `src/growth.rs` `test_two_strain_state_serde_roundtrip` | `tests/growth.tcyr` `test_two_strain_state_serde_roundtrip` |
| `src/lp.rs` `test_extra_ge_constraint` | `tests/lp.tcyr` `test_extra_ge_constraint` |
| `src/lp.rs` `test_free_and_reflected_variables` | `tests/lp.tcyr` `test_free_and_reflected_variables` |
| `src/lp.rs` `test_infeasible` | `tests/lp.tcyr` `test_infeasible` |
| `src/lp.rs` `test_invalid_bounds_rejected` | `tests/lp.tcyr` `test_invalid_bounds_rejected` |
| `src/lp.rs` `test_random_lps_match_vertex_enumeration` | `tests/lp.tcyr` `test_random_lps_match_vertex_enumeration` |
| `src/lp.rs` `test_redundant_rows` | `tests/lp.tcyr` `test_redundant_rows` |
| `src/lp.rs` `test_textbook_lp` | `tests/lp.tcyr` `test_textbook_lp` |
| `src/metabolism.rs` `test_competitive_inhibition` | `tests/metabolism.tcyr` `test_competitive_inhibition` |
| `src/metabolism.rs` `test_competitive_inhibition_zero_inhibitor` | `tests/metabolism.tcyr` `test_competitive_inhibition_zero_inhibitor` |
| `src/metabolism.rs` `test_duplicate_metabolite_in_reaction` | `tests/metabolism.tcyr` `test_duplicate_metabolite_in_reaction` |
| `src/metabolism.rs` `test_emax_at_ec50` | `tests/metabolism.tcyr` `test_emax_at_ec50` |
| `src/metabolism.rs` `test_emax_high_concentration` | `tests/metabolism.tcyr` `test_emax_high_concentration` |
| `src/metabolism.rs` `test_emax_zero_concentration` | `tests/metabolism.tcyr` `test_emax_zero_concentration` |
| `src/metabolism.rs` `test_fba_branch_choice` | `tests/metabolism.tcyr` `test_fba_branch_choice` |
| `src/metabolism.rs` `test_fba_closed_network_has_zero_flux` | `tests/metabolism.tcyr` `test_fba_closed_network_has_zero_flux` |
| `src/metabolism.rs` `test_fba_dimension_mismatch` | `tests/metabolism.tcyr` `test_fba_dimension_mismatch` |
| `src/metabolism.rs` `test_fba_infeasible` | `tests/metabolism.tcyr` `test_fba_infeasible` |
| `src/metabolism.rs` `test_fba_rejects_inverted_or_nan_bounds` | `tests/metabolism.tcyr` `test_fba_rejects_inverted_or_nan_bounds` |
| `src/metabolism.rs` `test_fba_result_serde_roundtrip` | `tests/metabolism.tcyr` `test_fba_result_serde_roundtrip` |
| `src/metabolism.rs` `test_fba_reversible_reaction` | `tests/metabolism.tcyr` `test_fba_reversible_reaction` |
| `src/metabolism.rs` `test_fba_simple_linear` | `tests/metabolism.tcyr` `test_fba_simple_linear` |
| `src/metabolism.rs` `test_fba_unbounded_is_error` | `tests/metabolism.tcyr` `test_fba_unbounded_is_error` |
| `src/metabolism.rs` `test_fermentation_atp` | `tests/metabolism.tcyr` `test_fermentation_atp` |
| `src/metabolism.rs` `test_fermentation_serde_roundtrip` | `tests/metabolism.tcyr` `test_fermentation_serde_roundtrip` |
| `src/metabolism.rs` `test_fva_fraction_relaxes_ranges` | `tests/metabolism.tcyr` `test_fva_fraction_relaxes_ranges` |
| `src/metabolism.rs` `test_fva_invalid_fraction` | `tests/metabolism.tcyr` `test_fva_invalid_fraction` |
| `src/metabolism.rs` `test_fva_parallel_isozymes` | `tests/metabolism.tcyr` `test_fva_parallel_isozymes` |
| `src/metabolism.rs` `test_fva_returns_ranges` | `tests/metabolism.tcyr` `test_fva_returns_ranges` |
| `src/metabolism.rs` `test_glycolysis_atp` | `tests/metabolism.tcyr` `test_glycolysis_atp` |
| `src/metabolism.rs` `test_hill_at_k` | `tests/metabolism.tcyr` `test_hill_at_k` |
| `src/metabolism.rs` `test_hill_cooperativity` | `tests/metabolism.tcyr` `test_hill_cooperativity` |
| `src/metabolism.rs` `test_hill_extreme_inputs_finite` | `tests/metabolism.tcyr` `test_hill_extreme_inputs_finite` |
| `src/metabolism.rs` `test_hill_n1_equals_michaelis_menten` | `tests/metabolism.tcyr` `test_hill_n1_equals_michaelis_menten` |
| `src/metabolism.rs` `test_inconsistent_s_matrix_is_error_not_panic` | `tests/metabolism.tcyr` `test_inconsistent_s_matrix_is_error_not_panic` |
| `src/metabolism.rs` `test_inhibition_type_serde_roundtrip` | `tests/metabolism.tcyr` `test_inhibition_type_serde_roundtrip` |
| `src/metabolism.rs` `test_inhibition_types_differ` | `tests/metabolism.tcyr` `test_inhibition_types_differ` |
| `src/metabolism.rs` `test_lineweaver_burk` | `tests/metabolism.tcyr` `test_lineweaver_burk` |
| `src/metabolism.rs` `test_lineweaver_burk_line` | `tests/metabolism.tcyr` `test_lineweaver_burk_line` |
| `src/metabolism.rs` `test_metabolic_network_serde_roundtrip` | `tests/metabolism.tcyr` `test_metabolic_network_serde_roundtrip` |
| `src/metabolism.rs` `test_michaelis_menten_at_km` | `tests/metabolism.tcyr` `test_michaelis_menten_at_km` |
| `src/metabolism.rs` `test_michaelis_menten_high_substrate` | `tests/metabolism.tcyr` `test_michaelis_menten_high_substrate` |
| `src/metabolism.rs` `test_michaelis_menten_zero_substrate` | `tests/metabolism.tcyr` `test_michaelis_menten_zero_substrate` |
| `src/metabolism.rs` `test_net_atp` | `tests/metabolism.tcyr` `test_net_atp` |
| `src/metabolism.rs` `test_net_atp_missing_metabolite` | `tests/metabolism.tcyr` `test_net_atp_missing_metabolite` |
| `src/metabolism.rs` `test_net_production` | `tests/metabolism.tcyr` `test_net_production` |
| `src/metabolism.rs` `test_net_production_wrong_length` | `tests/metabolism.tcyr` `test_net_production_wrong_length` |
| `src/metabolism.rs` `test_network_dimensions` | `tests/metabolism.tcyr` `test_network_dimensions` |
| `src/metabolism.rs` `test_network_serde_roundtrip` | `tests/metabolism.tcyr` `test_network_serde_roundtrip` |
| `src/metabolism.rs` `test_noncompetitive_does_not_change_km` | `tests/metabolism.tcyr` `test_noncompetitive_does_not_change_km` |
| `src/metabolism.rs` `test_noncompetitive_inhibition_reduces_rate` | `tests/metabolism.tcyr` `test_noncompetitive_inhibition_reduces_rate` |
| `src/metabolism.rs` `test_noncompetitive_inhibition_zero_inhibitor` | `tests/metabolism.tcyr` `test_noncompetitive_inhibition_zero_inhibitor` |
| `src/metabolism.rs` `test_oxidative_phosphorylation_atp` | `tests/metabolism.tcyr` `test_oxidative_phosphorylation_atp` |
| `src/metabolism.rs` `test_reaction_serde_roundtrip` | `tests/metabolism.tcyr` `test_reaction_serde_roundtrip` |
| `src/metabolism.rs` `test_steady_state_balanced` | `tests/metabolism.tcyr` `test_steady_state_balanced` |
| `src/metabolism.rs` `test_steady_state_zero_flux` | `tests/metabolism.tcyr` `test_steady_state_zero_flux` |
| `src/metabolism.rs` `test_stoichiometric_matrix_values` | `tests/metabolism.tcyr` `test_stoichiometric_matrix_values` |
| `src/metabolism.rs` `test_total_aerobic_atp` | `tests/metabolism.tcyr` `test_total_aerobic_atp` |
| `src/metabolism.rs` `test_uncompetitive_inhibition_reduces_rate` | `tests/metabolism.tcyr` `test_uncompetitive_inhibition_reduces_rate` |
| `src/metabolism.rs` `test_uncompetitive_inhibition_zero_inhibitor` | `tests/metabolism.tcyr` `test_uncompetitive_inhibition_zero_inhibitor` |
| `src/rng.rs` `test_ln_factorial_matches_direct_sum` | `tests/rng.tcyr` `test_ln_factorial_matches_direct_sum` |
| `src/rng.rs` `test_matches_original_inline_generator` | `tests/rng.tcyr` `test_matches_original_inline_generator` |
| `src/rng.rs` `test_poisson_large_lambda_not_capped` | `tests/rng.tcyr` `test_poisson_large_lambda_not_capped` |
| `src/rng.rs` `test_poisson_ptrs_moments` | `tests/rng.tcyr` `test_poisson_ptrs_moments` |
| `src/rng.rs` `test_poisson_small_lambda_moments` | `tests/rng.tcyr` `test_poisson_small_lambda_moments` |
| `src/rng.rs` `test_reproducible` | `tests/rng.tcyr` `test_reproducible` |
| `src/rng.rs` `test_uniform_range` | `tests/rng.tcyr` `test_uniform_range` |
| `src/taxonomy.rs` `test_beta_lactam_susceptible` | `tests/taxonomy.tcyr` `test_beta_lactam_susceptible` |
| `src/taxonomy.rs` `test_can_form_endospores` | `tests/taxonomy.tcyr` `test_can_form_endospores` |
| `src/taxonomy.rs` `test_cell_shape_elongated` | `tests/taxonomy.tcyr` `test_cell_shape_elongated` |
| `src/taxonomy.rs` `test_cell_shape_serde_roundtrip` | `tests/taxonomy.tcyr` `test_cell_shape_serde_roundtrip` |
| `src/taxonomy.rs` `test_domain_eukaryotic` | `tests/taxonomy.tcyr` `test_domain_eukaryotic` |
| `src/taxonomy.rs` `test_domain_prokaryotic` | `tests/taxonomy.tcyr` `test_domain_prokaryotic` |
| `src/taxonomy.rs` `test_domain_serde_roundtrip` | `tests/taxonomy.tcyr` `test_domain_serde_roundtrip` |
| `src/taxonomy.rs` `test_gram_stain_outer_membrane` | `tests/taxonomy.tcyr` `test_gram_stain_outer_membrane` |
| `src/taxonomy.rs` `test_gram_stain_serde_roundtrip` | `tests/taxonomy.tcyr` `test_gram_stain_serde_roundtrip` |
| `src/taxonomy.rs` `test_likely_motile` | `tests/taxonomy.tcyr` `test_likely_motile` |
| `src/taxonomy.rs` `test_microbial_profile_eq_and_hash` | `tests/taxonomy.tcyr` `test_microbial_profile_eq_and_hash` |
| `src/taxonomy.rs` `test_microbial_profile_serde_roundtrip` | `tests/taxonomy.tcyr` `test_microbial_profile_serde_roundtrip` |
| `src/taxonomy.rs` `test_oxygen_requirement_serde_roundtrip` | `tests/taxonomy.tcyr` `test_oxygen_requirement_serde_roundtrip` |
| `src/taxonomy.rs` `test_oxygen_tolerates` | `tests/taxonomy.tcyr` `test_oxygen_tolerates` |
| `tests/integration.rs` `test_competition_outcome_coexistence` | `tests/growth.tcyr` `integration_competition_outcome_coexistence` |
| `tests/integration.rs` `test_diffusion_proportional_to_nutrient` | `tests/biofilm.tcyr` `integration_diffusion_proportional_to_nutrient` |
| `tests/integration.rs` `test_dna_to_protein_pipeline` | `tests/genetics.tcyr` `test_integration_dna_to_protein_pipeline` |
| `tests/integration.rs` `test_doubling_time_1hr` | `tests/growth.tcyr` `integration_doubling_time_1hr` |
| `tests/integration.rs` `test_exponential_growth_doubles` | `tests/growth.tcyr` `integration_exponential_growth_doubles` |
| `tests/integration.rs` `test_gc_content_50_percent` | `tests/genetics.tcyr` `test_integration_gc_content_50_percent` |
| `tests/integration.rs` `test_glycolysis_2_atp` | `tests/metabolism.tcyr` `test_integration_glycolysis_2_atp` |
| `tests/integration.rs` `test_hardy_weinberg_p06` | `tests/genetics.tcyr` `test_integration_hardy_weinberg_p06` |
| `tests/integration.rs` `test_herd_immunity_60_percent` | `tests/epidemiology.tcyr` `test_integration_herd_immunity_60_percent` |
| `tests/integration.rs` `test_inhibition_reduces_rate` | `tests/metabolism.tcyr` `test_integration_inhibition_reduces_rate` |
| `tests/integration.rs` `test_metabolic_network_steady_state` | `tests/metabolism.tcyr` `test_integration_metabolic_network_steady_state` |
| `tests/integration.rs` `test_michaelis_menten_at_km` | `tests/metabolism.tcyr` `test_integration_michaelis_menten_at_km` |
| `tests/integration.rs` `test_monod_at_high_substrate` | `tests/growth.tcyr` `integration_monod_at_high_substrate` |
| `tests/integration.rs` `test_quorum_sensing_threshold` | `tests/biofilm.tcyr` `integration_quorum_sensing_threshold` |
| `tests/integration.rs` `test_r_naught_2_5` | `tests/epidemiology.tcyr` `test_integration_r_naught_2_5` |
| `tests/integration.rs` `test_reverse_complement_involution` | `tests/genetics.tcyr` `test_integration_reverse_complement_involution` |
| `tests/integration.rs` `test_taxonomy_serde_roundtrip` | `tests/taxonomy.tcyr` `integration_taxonomy_serde_roundtrip` |
| `tests/integration.rs` `test_vaccination_suppresses_r_eff` | `tests/epidemiology.tcyr` `test_integration_vaccination_suppresses_r_eff` |
| `tests/validation.rs` `validate_aerobic_atp_yield` | `tests/metabolism.tcyr` `test_validate_aerobic_atp_yield` |
| `tests/validation.rs` `validate_amino_acid_mw_extremes` | `tests/genetics.tcyr` `test_validate_amino_acid_mw_extremes` |
| `tests/validation.rs` `validate_competitive_inhibition_vmax_unchanged` | `tests/metabolism.tcyr` `test_validate_competitive_inhibition_vmax_unchanged` |
| `tests/validation.rs` `validate_covid_herd_immunity` | `tests/epidemiology.tcyr` `test_validate_covid_herd_immunity` |
| `tests/validation.rs` `validate_ecoli_doubling_time` | `tests/growth.tcyr` `validate_ecoli_doubling_time` |
| `tests/validation.rs` `validate_ecoli_gc_range` | `tests/genetics.tcyr` `test_validate_ecoli_gc_range` |
| `tests/validation.rs` `validate_kyte_doolittle_extremes` | `tests/genetics.tcyr` `test_validate_kyte_doolittle_extremes` |
| `tests/validation.rs` `validate_measles_herd_immunity` | `tests/epidemiology.tcyr` `test_validate_measles_herd_immunity` |
| `tests/validation.rs` `validate_michaelis_menten_identity` | `tests/metabolism.tcyr` `test_validate_michaelis_menten_identity` |
| `tests/validation.rs` `validate_monod_half_saturation` | `tests/growth.tcyr` `validate_monod_half_saturation` |
| `tests/validation.rs` `validate_noncompetitive_reduces_vmax` | `tests/metabolism.tcyr` `test_validate_noncompetitive_reduces_vmax` |
| `tests/validation.rs` `validate_sir_population_conservation` | `tests/epidemiology.tcyr` `test_validate_sir_population_conservation` |
| `tests/validation.rs` `validate_standard_genetic_code` | `tests/genetics.tcyr` `test_validate_standard_genetic_code` |
| `tests/validation.rs` `validate_vaccination_suppresses_transmission` | `tests/epidemiology.tcyr` `test_validate_vaccination_suppresses_transmission` |
