# The module library

This directory is the module library that libcuflynx, PhLynx and CUFLynx load. It is organised by
**module_type**, each with its **versions** (the maths) and each version's **parameterisations**
(parameter sets). This file describes the layout, the naming and placement rules, how models use
versions and parameterisations (each use is an **instance**), and what is tested at each level. `directory_schema.json` is the machine-readable form
of the layout, and `tests/test_structure.py` checks the tree against it.

## Layout

```
modules/
  README.md                         this file
  directory_schema.json             the layout, machine-readable (tests/test_structure.py checks it)
  <category>/[<subcategory>/...]    physiological grouping only: subcategories and module_types, no files
    <module_type>/                  a directory with versions/ is a module_type (it may also sit directly in modules/)
      <module_type>.html            report across the versions (generated)
      <nested module_type>/         a module_type that only exists within this one, laid out the same way
                                    (its own versions/, and possibly module_types nested in it)
      versions/
        <version>/                  version == the config entry's module_subtype
          <module_type>_<version>_modules.cellml         its CellML component
          <module_type>_<version>_modules_config.json    exactly one config entry, with "default_parameterisation"
          <module_type>_<version>_units.cellml           the units it uses (and what they depend on)
          <module_type>_<version>_verification_config.json   what the checks run (see "The version spec")
          <module_type>_<version>_tests.yaml             review and record-keeping (see "The version spec")
          <module_type>_<version>_references.bib         BibTeX entries its parameters and its required_citations cite
          <module_type>_<version>_references_proposed.bib   citations proposed for review (optional)
          <module_type>_<version>_bondgraph.svg          its bond graph as a CellDL document (optional; see "Versions", "Sources")
          <module_type>_<version>_bondgraph.ttl          that document's BG-RDF, the same graph (optional)
          <module_type>_<version>_annotations.ttl        PhLynx's annotation sidecar for the component, OMEX-Metadata Turtle (optional)
          <module_type>_<version>.html                   version report (generated)
          risk/                                          joint failure-risk analysis (make risk; committed)
          figures/                                       figures shown in the version report (tests.yaml "figures"; optional)
          plots/  results/                               written by the tests (not committed)
          parameterisations/
            <p>/                                         a parameterisation; p == its obs_data_name
              <p>_parameters.json                        nested values (see "Parameterisations")
              <p>_obs_data.json                          calibration and held-out validation data (optional)
              <p>_params_for_id.json                      parameters to calibrate, with bounds (optional)
              <p>_calibrated_parameters.json             a calibration's result (committed with calibrate keep)
              <p>_calibration.json                       calibration summary: method, cost, values, date (committed)
              SOURCES.md, raw data files                 where the data came from (e.g. hudson_bay_lynx_hare.csv)
              source_figures/                            screenshots of the publication figures/tables the data came from
                source_figures.json                      [{"file", "source", "caption", "items"}]; required for data from a paper or book
```

**Versions, parameterisations and instances.** Three words name what a model is built from:
- a **version** is different maths: its own CellML component, config, units and tests, in
  `versions/<version>/`;
- a **parameterisation** is the same maths with other values: one named parameter set of a
  version, with its data, calibration and source figures, in
  `versions/<version>/parameterisations/<name>/`. The config's `"default_parameterisation"` names the
  one used when nothing else is named;
- an **instance** is one use of a version in a network: a module-array record (or a record of a
  supermodule's own module array, a submodule). It names the parameterisation it uses with
  `"parameterisation"` (default: the version's `default_parameterisation`; a submodule names none,
  see "Supermodule versions"). Several instances may share one parameterisation, and the model's own
  parameters file can still change any value for one instance.

The top level of `modules/` holds categories and one module_type, `heart`:

| Directory | Holds |
|---|---|
| `vessels/compartments`, `vessels/junctions`, `vessels/terminals`, `vessels/microvasculature`, `vessels/properties` | 0D vessel segments, junctions, terminal beds, microvascular networks, wall material laws |
| `heart` (a module_type) | the heart's versions (monolithic: `vp`, `vp_Ca`, `vp_wCont`, `vp_devel` and the former alternative hearts, see below; supermodule: `Argus2026_v01`), with the nested module_types `cardiac_clock`, `chamber` and `valve` |
| `cell`, `cell/ion_channels` | cell mechanisms, one module_type each (`Ca_handling`, `membrane_potential`, `ion_concentrations`, `reversal_potentials`, `neurotransmitter_release`; every channel, pump and exchanger in `cell/ion_channels`); `cell/neuron` is the module_type neuron, with its anatomical parts (soma, axon, varicosity) nested in it |
| `respiratory` | lungs, gas exchange and transport |
| `control` | baroreflex, autonomic control, effectors, observers, PID control |
| `boundary_conditions` | inlet/outlet pressures and flows, generators, stimuli |
| `coupling` | 0D-1D coupling, volume sums |
| `transport` | tissue diffusion |
| `organs` | organ-level volume control |
| `benchmarks` | test problems (Lotka-Volterra, Van der Pol, FitzHugh-Nagumo, two minima, delay) |

`modules/poiseuille_transport/` and `modules/system/` are another session's work in the old layout and
are excluded from the schema (`directory_schema.json`, `excluded`) until they move.

## Nested module_types

**A module_type may contain the module_types that only exist within it.** Any directory with a
`versions/` directory is a module_type. Its other subdirectories that have `versions/` are **nested
module_types**, which may nest again. A nested module_type is a full module_type: its own versions,
parameterisations, tests and reports, and it is named in configs and module arrays by its name alone
(`"module_type": "soma"`), never by its path. Only where it sits on disk says that it belongs to its
parent.

```
modules/
  heart/                                  module_type heart (directly in modules/)
    versions/vp/ vp_wCont/ vp_wCont_ASD/ ... Argus2026_v01/
    cardiac_clock/versions/Liang2009_v01/ controlled/   nested: used only in heart
    chamber/versions/vv/                         nested: used only in heart
    valve/versions/pp/ pp_linear/ pp_rmod/       nested: used only in heart
  cell/                                   category (there is no module_type "cell")
    neuron/                               module_type neuron
      versions/sympathetic/
      axon/versions/sympathetic_monolithic_v01/      nested: an anatomical part of the neuron
      soma/versions/sympathetic/ sympathetic_monolithic_v01/        nested in neuron
      varicosity/versions/sympathetic/ sympathetic_monolithic_v01/  nested in neuron
    Ca_handling/versions/SN_soma_Argus2026_v01/ SN_varicosity_Argus2026_v01/ cardiomyocyte_Paci2013_v01/
    membrane_potential/  ion_concentrations/  reversal_potentials/  neurotransmitter_release/
    ion_channels/                         category: channels, pumps and exchangers
      i_Na/  i_CaL/  i_NaK/  ...
```

The soma and varicosity supermodules are built from the mechanism types (`Ca_handling`,
`membrane_potential`, ...) and the channels; those are not nested in them, because every cell has
them (see "Placement and naming").

**Categories remain only for grouping where no module_type of that meaning exists**: `cell`,
`cell/ion_channels`, `vessels/...`, `control`, ... A category is never put
beside a module_type of the same meaning: there is no category `cell/neurons` holding a module_type
`neuron`, and no category `cardiac` holding a module_type `heart`. The module_type holds its parts
itself.

**Used only within its parent.** A nested module_type is used only inside its parent: every
supermodule submodule and every test-harness record (`harness.module_array` in a verification config)
that names it belongs to a version of the parent, of a module_type nested (at any depth) in the
parent, or of the nested module_type itself. `tests/test_structure.py` checks this. System models are
exempt: they may wire a parent's parts explicitly, e.g. `system_models/cellular/SN_simple_flat` (the
soma and varicosity parts, wired by hand) and the closed-loop models (the heart as cardiac clock,
chamber and valve records).

The category of a nested module_type is the category path above its outermost enclosing module_type
(`cell` for neuron, soma and varicosity; none for heart and its nested module_types, which form
their own group, `heart`, in the site index).

Selecting a module_type by name (`--module neuron`, `MODULE=heart`) selects it **and the module_types
nested in it**. A path under `modules/` selects everything below it (`--module cell/neuron`: neuron,
axon, soma and varicosity).

## Placement and naming

The rules of 2026-10-06 (approved on `reviews/library_restructure_proposal.html`, applied by
`tools/restructure_modules.py`):

1. **Name by mechanism.** A module type is named after the mechanism it models (`Ca_handling`,
   `membrane_potential`, `ion_concentrations`, `neurotransmitter_release`, `i_Na`, ...), never after
   the cell, compartment, system or author it was built for. Type names never carry surnames or years.
2. **Placement.** A type sits in the most general category where its mechanism is meaningful: Ca
   handling exists in every cell, so `cell/Ca_handling`; ion channels, pumps and exchangers are
   `cell/ion_channels/<channel>`.
3. **Nesting.** Nest a type only when it is an anatomical part of its parent:
   `cell/neuron/{soma,axon,varicosity}`, `heart/{chamber,valve,cardiac_clock}`. Parts are
   supermodules whose versions are cell or organ types (`soma/sympathetic`). No directory name
   appears twice in the tree, and no two sibling categories or types mean the same thing (one
   `heart/`, no `cardiac/`).
4. **Version or parameterisation: compare the equations.**
   - **Different maths is a version**, named `<system>_<compartment>_<Source><Year>_vXX`
     (`Ca_handling/versions/SN_soma_Argus2026_v01`), or `<system>_<Source><Year>_vXX` without a
     compartment (`membrane_potential/versions/cardiomyocyte_Paci2013_v01`), or `<Source><Year>_vXX`
     where the system adds nothing (ion channels: `i_Na/versions/Tao2011_v01`). `Source` is the first
     author's surname in ASCII CamelCase (`HernandezCruz1997`); the owner's unpublished or modified
     models use `ArgusUNPUBLISHED`; an SI-unit duplicate adds `_SI`; a superseded formulation ends
     `_OLD`.
   - **Same maths with different parameter values is a parameterisation** of the existing version
     (`versions/<v>/parameterisations/<name>`).
   - Vessel-network modules keep their port prefix first (`vp_wCont_ASD`), because libcuflynx reads
     a vessel's module subtype's first two letters as its inlet/outlet port kinds (see "Versions").
5. **One mechanism across cell types.** Modules of the same mechanism built for different cells or
   compartments join one type as versions or parameterisations (rule 4). Versions of one type expose
   compatible ports where the mechanism allows; where they cannot (e.g. a bond-graph pump beside
   current-law pumps), the difference is allowed and documented (below).
6. **required_citations.** Every version's `modules_config.json` entry has
   `"required_citations": [bib keys]`: the papers whose *model* the version's equations come from
   (not the per-parameter value sources, which stay in the CSV `data_reference`). Each key is in the
   version's `references.bib` and follows `<surname><year><first significant title word>`, all
   lowercase (`belluzzi1986quantitative`). A supermodule lists its own; its report and its OMEX
   archives add its submodules'. See "Citations" below.

**Version or parameterisation, in short.** Before adding a version, compare its equations with the
type's existing versions. Identical equations (same variables, same relations) with other parameter
values are a parameterisation of that version, even when they were built for another cell or organ; any change to
an equation, a state or a port's variables is a version.

**Ports may differ between versions of one type.** Versions of a type usually share their ports, so
one can replace another in a model. When the mechanism does not allow it (the Paci and Tao membrane
equations take one port per named current, the SN versions one summed membrane-current port; the
bond-graph Na/K-ATPase cycle has chemostat ports, the current-law pumps a current port), the versions
keep their own ports. This is allowed, and documented: each version's notes (tests.yaml `notes`) end
with the type's port table, "Ports of the versions of <type>", listing every (direction, port_type)
and the variables each version gives it (written by `tools/restructure_modules.py`; update it when a
version's ports change). No structure check compares ports across versions.

**nn.** No version name starts with `nn` (no boundary condition): a former `nn_<x>` is `<x>`
(`inlet_flow/constant`, `cardiac_clock/controlled`) and a former plain `nn` is named by its source.
The exceptions are `coupling/FV1D_vessel/nn` and `coupling/FV1D_volume_sum/nn`, whose pairs
libcuflynx writes itself in 1D-coupled models. `tests/test_structure.py` checks this.

**Superseded.** The earlier "most specific place covering its uses" rule (which nested the SN parts
in soma and varicosity) and the `cell/cardiomyocytes` category. `tools/restructure_modules_renames.json`
lists every old (module_type, version) and its new pair; `physiome_modules_testing.library.legacy_renames()` reads
it, so circulatory_autogen's own models and older module arrays still resolve.

**Renaming a version later** (e.g. in a review, to follow the naming rule) is module content: the
module PR moves the version's directory and files, updates the records naming it, and adds an entry
to `modules/version_renames.json` (`[{"from": [module_type, old version], "to": [module_type, new
version], "reason": "..."}]`, in order). `legacy_renames()` applies these last, following each old name
(circulatory_autogen's included) to the newest, and `tests/test_structure.py` checks that every target
exists, that no renamed-from version is left, and that each entry gives its reason.
`modules/renames.json`, which libcuflynx reads, is written from `legacy_renames()`
(`python -m physiome_modules_testing.release renames`; README "Releases"): rewrite it in the same module PR.

## Versions

A version is one piece of math for a module_type: one CellML component and one config entry. **The
version's name is the config entry's `module_subtype`**, so a model picks a version with
`"module_subtype"`.

**Sources.** A version's math is written in one of two places, its source:
- its CellML, `<module_type>_<version>_modules.cellml`, edited directly or exported from PhLynx; or
- its CellDL document, `<module_type>_<version>_bondgraph.svg`, a bond graph drawn in the CellDL editor, with its
  BG-RDF also in `_bondgraph.ttl`. The CellML is then the one PhLynx's converter (`@physiomelinks/bg2cellml`) makes
  from the document, saved as `_modules.cellml`.

Every version has its CellML: libcuflynx, PhLynx and CUFLynx load it. A version with both is tested to be one model
(`bondgraph_cellml_test`): the CellML the converter makes from the document must simulate as the saved CellML does.
Where they differ, the saved CellML is the one used and the CellDL test fails, until one is changed to match the
other. Neither is written by a script: a tool may help (a check, a conversion), but its output is not the place to
edit.
- **Names** follow "Placement and naming", rule 4: `<Source><Year>_vXX` (`Paci2013_v01`,
  `Tao2011_v01`, `ArgusUNPUBLISHED_v01`), with `<system>_` and `<compartment>_` in front where they
  tell versions apart (`SN_soma_Argus2026_v01`, `cardiomyocyte_Paci2013_v01`), `_SI` and `_OLD`
  suffixes. Vessel versions keep their descriptive subtypes (`vp`, `pp_nonlinear`, `vv_noI_SI`).
- **The port-letter constraint.** libcuflynx reads a vessel's module_subtype's first two letters as
  the inlet and outlet port kinds (`pp`, `pv`, `vp`, `vv`), and only a vessel's (a module with vessel
  ports whose subtype starts with one of the four: `libcuflynx.utilities.vessel_bc`). So a vessel
  version name starts with its port letters, and any other version may have any name (`lv_...`,
  `SN_soma_...`); it should still not start with `pp`, `pv`, `vp` or `vv` unless it follows that
  convention.
- **A module_type folded into another keeps its port letters first.** When a former module_type
  becomes a version of another, the version is named `<old module_subtype>_<old module_type suffix>`,
  so its first two letters (and so libcuflynx's connection rule) are unchanged. The alternative hearts
  became versions of `heart` this way:

  | Former (module_type, module_subtype) | Now (`heart`, version) |
  |---|---|
  | `heart_ASD`, `vp_wCont` | `vp_wCont_ASD` |
  | `heart_LVprop`, `vp` | `vp_LVprop` |
  | `heart_new_valve`, `vp` | `vp_new_valve` |
  | `heart_nonstiff`, `vp_wCont` | `vp_wCont_nonstiff` |
  | `heart_simple`, `vp` | `vp_simple` |
  | `heart_simple_2`, `vp` | `vp_simple_2` (now `vp_simple_SI`) |
  | `heart_simple_OLD`, `vp` | `vp_simple_OLD` |

  Their CellML components keep their names (`heart_new_valve`, `heart_nonstiff`, ...), so generated
  models are unchanged. `physiome_modules_testing.library.legacy_renames()` maps circulatory_autogen's old pairs
  to these (`HEART_VERSION_RENAMES`).
- **Shared components.** libcuflynx finds CellML components by name across the whole library, so two
  versions can't define components with the same name. A component that several old entries shared
  was copied into each version and renamed `<component>__<module_type>_<version>` (in the CellML and
  in the config's `component_type`). The generated model names every component after its vessel, so
  results are unchanged.

**Licence and creator.** Every config entry has two record-keeping keys, after `default_parameterisation`:
- `"licence"`: the SPDX id of the licence the version is published under. It is one of `CC0-1.0`
  (the default, chosen as the most open), `CC-BY-4.0`, `MIT`, `Apache-2.0` and `0BSD`
  (`physiome_modules_testing.library.LICENCES`). The version page links it to its SPDX page.
- `"creator"`: a list of the names of the people who created the version, e.g. `["A. Author"]`. It is `[]`
  until the creators are given in review, and the version page shows "creator: not set (to be given in
  review)" until then.

`tests/test_structure.py` checks both keys in every entry. libcuflynx's config schema allows extra
keys (these, and the citation keys below), and both config formats carry them unchanged (`library.normalise_config_entry`,
`library.to_phlynx_entry`). The tools that write new config entries (`tools/restructure_to_versions.py`,
`tools/import_from_libcuflynx.py`, `tools/split_module.py`) add them with `library.with_record_keys`.

**Citations.** Every config entry names the papers its model is built on, after `creator`:
- `"required_citations"`: a non-empty list of BibTeX keys, each with its entry in the version's
  `<module_type>_<version>_references.bib`. These are the papers whose *model* (equations) the
  version implements, to be cited by anyone who uses it; the papers its parameter values come from
  are cited per parameter in the parameterisation CSVs' `data_reference` (`<key>; <note>`) and need not be
  listed here.
- `"required_citations_uncertain"`: the keys among them that are a best guess still to confirm
  (e.g. a primary source not checked equation by equation). Left out when there are none. The
  version page shows "(uncertain)" next to them.
- Models with no publication behind them cite placeholders, `@unpublished` entries whose note says
  they are placeholders: `argus2026sympathetic` (the planned sympathetic-neuron paper),
  `argus2026unpublished` (the owner's unpublished or modified models) and `gee2026unpublished` (the
  Gee and Argus respiratory-control work). Generic mechanisms with no model paper (constant
  boundary conditions, sums, observers, generic vessels) cite the software, `argus2026circulatory`
  (circulatory_autogen / libcuflynx and this library). Replace a placeholder with the real key when
  the paper exists.
- A supermodule lists the citations of its own (often a placeholder); its version page adds "From
  its submodules:" (each linked to the submodule's page), and its per-parameterisation OMEX archives carry
  its module array and the submodules' configs too.

The version page shows the required citations under the description, each linked to its entry in
the page's References. The initial lists come from the proposal approved on 2026-10-06
(`tools/required_citations.py`, which applies its rules and adds the missing .bib entries; re-running
it fills only entries without citations). A new version needs its own: the tools that write new config
entries leave `required_citations` out, and the structure test fails until it is given.

**BibTeX keys.** Every key is `<first author's surname><year><first significant title word>`, all
lowercase ASCII: `belluzzi1986quantitative`, `vanderpol1926relaxation` (particles join the surname),
`hernandezcruz1997ca` (accents and hyphens dropped); stopwords (a, an, the, on, of, in, for, to, and,
at, by, with, from, is, are) are skipped (`physiome_modules_testing.bib.convention_key`). One key per paper,
library-wide: the same paper has the same key in every version's .bib. Two different papers with the
same key take further title words (`<surname><year><first word><second word>`). Undated web pages have no year in
their key and are listed in `UNDATED_BIB_KEYS` in `tests/test_structure.py`. The library was rekeyed
to this convention on 2026-10-06 by `tools/rekey_bib.py` (old -> new in `tools/bib_rekey_map.json`;
four papers that had two keys each now have one). `tests/test_structure.py` checks the
convention, one key per DOI, and every version's required citations.

## Reduced versions

A version made by reducing another version (fewer states, fewer terms, a fitted surrogate) says what it was reduced
from and how, in its verification config, and `reduction_test` compares it with every version it names
(`physiome_modules_testing/reduction.py`):

```json
"reduction_method": "symbolic_steady_state",
"reduced_from": [
  {"module_type": "SGLT1", "version": "kinetic_Ai2025_v01",
   "outputs": {"v_SGLT1": "v_r6"},
   "points": [{"c_Glc_o": 1.0}, {"c_Glc_o": 10.0}],
   "rtol": 1e-6}
]
```

**`reduction_method`** is one of:

| Method | What it is | Compared by default |
|---|---|---|
| `symbolic_steady_state` | the parent's equations solved symbolically at steady state (some or all of its states at equilibrium) | `steady_state` |
| `operator_inference` | a low-dimensional model fitted to the parent's simulated trajectories | `time_course` |
| `manual_term_removal` | terms of the parent's equations removed by hand | `time_course` |
| `manual_term_grouping` | terms or parameters of the parent's equations grouped by hand into fewer | `time_course` |

Another method is written `{"name": "<method>", "description": "<what was done>"}`; the description is required.

**`reduced_from`** has one entry for each version it was reduced from. A version reduced in two steps names the
version of each step it should still match (the one before it, and the original if it should match that too).
A parent may have several entries, one per range of operating points, each with its own tolerance: where a
reduction is safe at a tight one, and where it is poor at a stated wide one.

| Key | Meaning |
|---|---|
| `module_type`, `version` | the version it was reduced from (the parent) |
| `description` | which points the entry covers and why its tolerance; shown above the entry's panels in the report's plot |
| `parameterisation` | the parent's parameterisation the reduction was made from (default: its default) |
| `reduced_parameterisation` | this version's parameterisation that corresponds to it (default: its default) |
| `compare` | `steady_state`: the outputs at the end of each run, both models settled; `time_course`: the outputs at every output time. Default: the method's (table above), `time_course` for an unlisted method |
| `outputs` | what is compared: `{this version's variable: the parent's}`, or a list of variables named the same in both. Each must be among its version's `outputs` |
| `parameters` | `{this version's parameter: the parent's}`, for the parameters of `points` and `sweep` whose names differ |
| `points` | operating points, `[{parameter: value}]`, each added to this version's `run_parameters` (default: one point, the `run_parameters` alone) |
| `sweep` | `{"ranges": {parameter: [min, max] or {min, max, points, scale} or {values}}}`: more points, one parameter at a time from the first point (the forms of `bc_sweep.ranges`) |
| `sim_time`, `pre_time`, `dt` | run settings for both models (default: each version's own; a `time_course` uses this version's for both, so they share a time grid) |
| `rtol`, `atol` | the two agree when \|reduced - parent\| <= atol + rtol x scale, the scale being \|parent\| (`steady_state`) or the largest \|parent\| of the run (`time_course`). `rtol` is required: how close a reduction must be is the modeller's decision, so it has no default |
| `settled_rtol` | `steady_state`: each output's change over the last tenth of the run, relative to its final value, must be at most this (default 1e-6) plus `atol`, in both models |

The test fails when any output at any point differs from any parent by more than its tolerance, when a `steady_state`
run has not settled, and when the annotations are incomplete (a method without a parent or the reverse, a parent or
parameterisation that does not exist, a version reduced from itself or in a cycle, no `rtol`, no `outputs`); the
structure test reports those too. The parameters of the two versions are not mapped by the test: where the reduced
version's values follow from the parent's (lumped constants), give each a parameterisation that holds the matching
values and name them in the entry.

## Parameterisations

A parameterisation is **a parameter set of a version: only the parameters change, never the maths**.
- **Parameters.** `<p>_parameters.json` is libcuflynx's nested parameters JSON, rooted at the version:
  its own variables at the top, without a vessel (libcuflynx renames `C` to `C_<vessel>` for the record,
  the instance, that uses it), and the version's `global_constant` variables it sets under `"global"`,
  which keep their plain names. A supermodule's parameterisation nests its instances' values under their
  names. Each parameter is `{"value", "units", "data_reference"[, "sourced"]}`:

  ```json
  {"schema_version": 1,
   "global": {"rho": {"value": 1050, "units": "Js2_per_m5", "data_reference": "known", "sourced": "no"}},
   "C": {"value": 1.2e-08, "units": "m3_per_Pa", "data_reference": "Liang_2009_Table_2", "sourced": "yes"}}
  ```

  `global`, `value` and `schema_version` are reserved: no instance or variable has those names.
  `cuflynx-upgrade parameters <file or directory>` converts the older CSVs.
- **Naming.** A parameterisation is named by its data set: its obs_data carries
  `"obs_data_name": "<p>"`, which must equal the directory's name.
- **One data file.** `<p>_obs_data.json` holds all of a parameterisation's data. Its `data_items`
  are what calibration fits. Held-out validation data goes in the same file, as `prediction_items`
  that carry a `value` (with `data_type`, `std`, and `obs_dt` for a series), named
  `<variable>_validation`; the protocol runs to the end of the held-out data. There is no separate
  validation file. Each held-out series also has scalar held-out features: constant prediction_items
  with an `operation` (`<variable>_max_validation`, `_min_`, `_mean_`), their value and std taken
  from the data. They are validated like the series, and they are the prediction items that
  libcuflynx's sensitivity analysis and emulation can include as features
  (`include_prediction_items` in `sa_options` / `emulator_settings`; only items with an operation,
  i.e. a scalar, are used). libcuflynx validates the calibrated model against these items
  (`validation_results.json`), and CUFLynx shows the result.
  `python -m physiome_modules_testing.calibrate from-csv ... --window 0 15 --validation-window 0 20` makes one
  (with the max / min / mean features; `--validation-features` chooses them).
- **The default parameterisation.** Every version has `default` (named in the config's
  `"default_parameterisation"`): the values an instance has unless its record names another
  parameterisation. The verification tests run at the default parameterisation's parameters.
- **Data parameterisations.** They currently hold the version's default values, plus their data, e.g.
  `benchmarks/Lotka_Volterra/versions/Lotka1925_v01/parameterisations/hudson_bay_lynx_hare/`. A kept
  calibration adds `<p>_calibrated_parameters.json` (the same form) and `<p>_calibration.json` beside them.
- **Recalibrating, and applying a calibration.** A calibration to data is always a libcuflynx run on
  a committed obs_data, never a hand calculation, so anyone can change the data and redo it:
  1. edit `<p>_obs_data.json` (values, std, protocol) or `<p>_params_for_id.json`;
  2. run the parameterisation's calibration test,
     `pytest tests/test_modules.py --component <module_type>/<version> -k 'calibrate and <p>' --include-unreviewed`
     (it writes `<p>_calibrated_parameters.json` and `<p>_calibration.json` to the version's
     `results/parameterisations/<p>/`, never into the library, so test runs leave it unchanged);
  3. to keep that calibration, run `python -m physiome_modules_testing.calibrate keep <module_type>/<version> <p>`: it copies
     both files into the parameterisation, to commit;
  4. to make the calibrated values the defaults, run
     `python -m physiome_modules_testing.calibrate apply <module_type>/<version> <p>` (`--dry-run` lists the changes first).

  `apply` copies the parameters of `<p>_params_for_id.json`, at their calibrated values, into every
  place that uses the version, whatever value it had there (no value-equality checks):
  - the version's default parameterisation (`<var>`);
  - every supermodule version with an instance of the version, recursively: in its template (its
    default parameterisation), `<instance>/<var>` of every such instance (soma/sympathetic:
    `i_M/rho_M`; the heart: `lv`, `ra`, `rv` and `la` alike for a chamber calibration), and
    `<instance>/<path>/<var>` through an instance of a supermodule over it (the neuron:
    `soma/i_M/rho_M`);
  - the system models with an instance of the version or of such a supermodule:
    `<vessel>[/<submodule path>]/<var>` (`heart/lv/E_A`, `SN/soma/i_M/rho_M`) in the model's default set,
    or, for a model with a calibration workflow, in its uncalibrated set (but a value that set gives its
    own `origin`), and `apply` reports the workflow stale (see "How system models use versions and parameterisations");
  - the monolithic counterparts named by a supermodule's `supermodule.equivalent` output_map
    (`<vessel>/<var>` in the `reproduces` system model, e.g. `soma_SN/rho_M`, and `<var>` in that
    vessel's version's default parameterisation).

  Only parameters a file already has are rewritten. Each reference becomes `Calibrated (libcuflynx) to
  parameterisations/<p>/<p>_obs_data.json: <note> (was <old value>; applied <date>)`. The
  `<note>` is the obs_data's optional `"calibration_note"`; an optional `"reference_key"` (a BibTeX key)
  prefixes the reference and marks the parameter sourced.

### Source figures

**Rule: data extracted from a paper or a book is shown beside its source.** When a
parameterisation's validation or calibration data were read from a publication (digitised from a
figure, copied from a table or the text), the parameterisation keeps a screenshot of that figure,
table or passage, and the report shows it next to its validation and calibration plots, so a reader can judge the
extraction and the fit against the original.

- **Where:** `parameterisations/<p>/source_figures/`: the images (PNG, cropped to the figure or
  table, readable, e.g. rendered with `pdftoppm -r 200` and cropped) and `source_figures.json`:
  ```json
  [{"file": "davis2020_fig3c.png", "source": "davis2020downregulation; Fig. 3C",
    "caption": "Wistar XE-991-sensitive I_M, hold -25 mV, step to -55 mV (digitised points in the obs_data)"}]
  ```
  `source` starts with the BibTeX key (in the version's references.bib) and names the figure,
  table or page; `caption` says what was extracted from it (its first sentence is shown under the
  figure, the rest folded as "Extraction notes").
- **Pairing with the plots:** the optional `items` lists the data items the figure holds: the
  `data_item_name` of the parameterisation's obs_data `data_items` / `prediction_items`, or a CSV
  baseline's compared model output (a key of `variables`):
  ```json
  [{"file": "mynard2012_fig5.png", "source": "mynard2012simple; Fig. 5 (p. 635)", "caption": "...",
    "items": ["zeta_normal"]},
   {"file": "mynard2012_fig4.png", "source": "mynard2012simple; Fig. 4 (p. 634)", "caption": "...",
    "items": ["A_eff_normal"]}]
  ```
  A figure that overlays several experiments' results lists all their items. The validation
  (baseline) and calibration tests plot each item on its own
  (`plots/<p>__validation_baseline__<item>.png`, `<p>__validation_calibrate__<item>.png`), except the
  items of a figure that holds several: those get one plot overlaying them on the same axes, a colour
  and legend entries per item (`<p>__validation_baseline__<item1>_<item2>.png`), to compare with the
  paper's figure. The report shows each test in two columns, "From the paper" (the source figures)
  and "Model vs data" / "Calibration results" (the plots), with each figure in the row of the plots of
  the items it lists. Without `items`, a parameterisation with exactly one figure pairs it with every
  plotted item (one overlaid plot when there are several); with several figures and no `items`
  nothing says which item belongs to which figure, so plots and figures are shown unpaired, after the
  paired rows.
- **When it is required:** for every parameterisation whose validation entry (verification_config
  `validation.<p>.baseline` / `.calibrate`) has a `source` and a `source_kind` of
  `"publication"`, the default when a source is given. Data that is not extracted from a
  publication declares `"source_kind": "dataset"` (a data file or database used as is) or
  `"synthetic"` (generated by a model, e.g. the FitzHugh-Nagumo and TwoMinima benchmarks) and needs
  no screenshot.
- **Checked by** `tests/test_structure.py::test_publication_data_has_source_figures` and
  `::test_source_figures_index` (the keys of `directory_schema.json`'s `source_figures.index_keys`;
  `items` names data items of the parameterisation).
  Parameterisations that predate the rule and still lack screenshots are listed in `MISSING_SOURCE_FIGURES` there;
  the list only shrinks. The report marks such a parameterisation "No source screenshot".
- **Copyright:** a cropped figure or table with its citation, kept for checking the extracted
  values, is the intent; don't include whole pages or more than the extraction needs.

### Data sources

**Rule: every calibration and validation data item says where it came from.** The items are a
parameterisation's obs_data `data_items` and `prediction_items`, and the validation baseline's scalar
`targets` and data columns (`validation.<p>.baseline` with a status other than pending, skipped or
not_applicable). An item's source combines two places, and `SOURCES.md` is the extension of the
`data_reference`:

1. its **`data_reference`** key in its data file: a string, `<BibTeX key>; <short note>`, never an object
   (as in libcuflynx, whose obs_data schema takes a string or null on data and prediction items:
   physiomelinks/circulatory_autogen#618, on CA master). The same holds for baseline targets and blocks.
   Everything else about the item (figure, how obtained, species, kind, sigma, ...) goes in its SOURCES.md
   section. An object `data_reference` fails `data_sources_test`, naming the item and its file. On a
   baseline with a data file, the baseline's own `data_reference` sources its columns.
2. its **section in `SOURCES.md`** beside the data (`parameterisations/<p>/SOURCES.md`, or a
   system model's directory). A Markdown heading of any level is the item's `data_item_name` (a target's
   `name`, a data column's name), exactly; a trailing ` — <value>` or `(note)` on the heading is ignored.
   The section runs to the next heading. Under it, optional labelled lines, then free prose (shown in the
   table's source cell). A heading with nothing under it is not a source:
   ```markdown
   ## c_Na_rest

   - Kind: assumed (not measured in an enterocyte)
   - Role: target
   - Source: ion-selective microelectrode reviews: cytosolic Na 10–20 mM in mammalian epithelia
   - Species/preparation: mammalian epithelial and cardiac cells
   - Primary read: 10–20 mM
   - Sigma: ± 4 mM covers that range.

   The weakest datum in the step, and the one to replace if an enterocyte measurement can be found.

   ## u_e_with_sugar

   - Kind: derived: term of u_e_depolarisation_with_sugar
   - Role: term

   ## mod/x

   - Kind: measured (pelt counts, thousands, a proxy for the hare population)
   - Data reference: hewitt1921conservation; via carpenter2018predator, the Stan example hudson-bay-lynx-hare.csv
   ```
   The two combine: the row takes the section's fields, and the `data_reference` is its source (it wins
   over a section's `Source`). An item with a `data_reference` and a section repeats
   it in the section as `- Data reference: <the identical string>`, not as
   `- Source:`; when that line is missing or the two strings differ, `data_sources_test` fails, naming the
   item and both files. An item with a section and no `data_reference` needs no such line.
   The table says where a row came from: `data_reference`, `SOURCES.md` or `data_reference + SOURCES.md`.
   Labels (`- Label: text` or `- **Label:** text`, case-insensitive): `Kind` (measured | assumed (why) |
   derived | synthetic | derived: term of <item>, each with an optional detail), `Role` (target | prediction | held out | term), `Data reference`
   (the item's `data_reference` string, repeated exactly), `Source` (or `Citation`) for an item without one,
   `Figure` / `Table`, `Obtained`, `Species/preparation` (or `Species`, `Preparation`, `Conditions`),
   `Primary read`, `Sigma` (why sigma was set or widened), `Note`. Value and sigma are always read from
   the data file, never from SOURCES.md. Headings that name no item (e.g. data proposed but not in the
   obs_data yet) are listed on the page and in the test's details, and don't fail. Text before the first
   item heading is ignored. The item's free-text `comment` is not a source: the table shows it beside
   "source missing".

**Kind** (what the number is) is read only from the section's `Kind` label:

- **measured**: read from an experiment (a paper's figure or table, a dataset);
- **assumed**: chosen without a measurement of this quantity, with the reason (`assumed (why)`);
- **derived**: calculated from other data, including a term of another item (`derived: term of <item>`);
- **synthetic**: model output used as data, e.g. a published model's simulated curves or a synthetic
  benchmark series.
 **Role** (how it is used) is the item's place in the data: a
`data_item` with weight > 0 is a target; a `prediction_item` with a value is held out, one without is a
prediction; a `data_item` with weight 0 is a term (below), never a target; a baseline item is validation.
A `Role` label that disagrees is flagged. **An item is used without being scored only by weight = 0**; a
std of very large order never marks it (a weight-1 item with std 1e20 is still a target). So every
`data_item` with weight 0 is a **term** of another item, usually one whose `operation_kwargs` names it
(x1/x2 of a subtraction or division): the page says "term of <item>, not a measurement", and its source must say so explicitly
(`Kind: derived: term of <item>`): it is not exempt. `term of <item>` without `derived:` fails, and when
another item's `operation_kwargs` names the term, `<item>` must be that item (the failure names it). A measurement kept out of the fit is a
`prediction_item`, not a weight-0 `data_item`.

- **The table:** each version page has a "Data sources" block (one table per parameterisation with
  data items: item with variable and operation, value, sigma with its rationale, source with figure,
  how obtained and primary read, species/preparation/conditions, kind, role; BibTeX keys link to the
  References) and a count in its header; a system-model page has one for its obs_data. The headers,
  tables and site index count each kind of problem: no source, Data reference mismatch/missing,
  data_reference not a string, term not labelled.
- **Checked by** `data_sources_test` (`tests/test_modules.py`, per version, no model run): it fails when
  any item has no source, a `data_reference` that is not a string, a term lacks its `derived: term of <item>` kind or names the wrong item, or an
  item's SOURCES.md section lacks or differs from its `data_reference`, and lists each item and where to
  add its source. It runs for unreviewed versions too; in CI their failures are warnings
  (`tools/ci_reviewed_failures.py`), so it gates reviewed versions and new sign-offs.
- **System models** are checked the same way by `system_data_sources_test` (`tests/test_systems.py`,
  `make system-sources`, in CI's structure job): a failure blocks a system model whose
  `<model>_system.yaml` has `reviewed: true` and warns for one not reviewed yet.

## How system models use versions and parameterisations

System models live in `../system_models/<category>/<model>/` (not in `modules/`; they are not
modules or supermodules). Each module-array record is an instance: it names a module_type, a
version and the parameterisation it uses:

```json
{"name": "aortic_root", "module_type": "arterial_simple", "module_subtype": "vv", "parameterisation": "default",
 "inp_instances": ["heart"], "out_instances": ["systemic_T", "volume_sum"]}
```

libcuflynx loads `<config dir>/parameterisations/<p>/<p>_parameters.json` for the record. With no
`"parameterisation"`, it uses the config's `default_parameterisation` if that file exists. **The
model's own parameter set wins** over the parameterisation's values, so a model only lists
what it changes. It is libcuflynx's nested JSON with the model's instances at the top
(`{"aortic_root": {"C": {...}}, "heart": {"lv": {"E_A": {...}}}, "global": {...}}`). Every record in `system_models/` names `"parameterisation": "default"`, and the version specs'
harness networks do the same.

A system model's directory:

```
system_models/<category>/<model>/
  <model>_module_array.json      its instances and connections (required)
  <model>_system.yaml            its spec: description or notes, sim_time, solver_info, equivalence, invariants (required)
  parameterisations/
    default/                     the model's values, which win over the parameterisations' (required)
      default_parameters.json
      default_calibration.json   with a workflow: the inputs default was calibrated from (written with it)
      <model>_calibration_workflow.json, <model>_operation_funcs.py (its functions file, optional),
      its obs_data and params_for_id, protocols/, SOURCES.md, notes   a model with a calibration workflow
    uncalibrated/                only for a model with a calibration workflow
      uncalibrated_parameters.json   the values the workflow starts from
  <model>_obs_data.json, <model>_params_for_id.json, SOURCES.md   a model without a workflow (optional)
  <model>_parameters_unfinished.json   (optional)
  <model>_phlynx.png             a screenshot of the model's root canvas in PhLynx (optional; the page's figure)
  <model>_phlynx_nodes.json      each PhLynx node's instance and pixel box in that screenshot (with the png)
  <model>.html                   its page (generated)
  reference/                     what it must reproduce (circulatory_autogen's original, with <model>.cellml generated from it, or a ready CellML model)
  plots/  results/               written by the system tests (not committed)
```

**Parameter sets.** `default` is what generation, the tests and users get, unless the spec's
`parameterisation` names another set. A model with a calibration workflow keeps the workflow, with
its functions file, obs_data, params_for_id, protocols/ and SOURCES.md, in `default/`, beside its
result; only the values it starts from are in `uncalibrated/uncalibrated_parameters.json` (the
workflow's `target.parameters`: `../uncalibrated/uncalibrated_parameters.json`). Its result is the
default set, written with `python -m physiome_modules_testing.system write-default <category>/<model> <run dir>`
(from a complete, current run; it also writes `default_calibration.json`, the sha256 of each input: the
files in `default/` but the result and notes, and `../uncalibrated/uncalibrated_parameters.json`).
Nothing else writes that default set. A module recalibration (`calibrate apply`) writes into
`uncalibrated` and leaves the workflow stale: `system_workflow_current_test` fails, and the model's
page says so, until the workflow is run again and its result written. Until then the default set keeps
the values fitted together, so it stays self-consistent. A model without a workflow has only `default`,
and `calibrate apply` writes into it.

**Every system model has a page**, as every version has its version page: `<model>.html`, generated by
`python -m physiome_modules_testing.report` beside the model (gitignored) and, with `--site`, at
`site/system_models/<category>/<model>/<model>.html`, listed under "System models" in `site/index.html`. It
is built from the module array, the parameter set it is generated with, the spec and the system tests' results, and holds:

- the model's name, description (the spec's `description`, else its first note) and notes;
- its figure. With `<model>_phlynx.png` and `<model>_phlynx_nodes.json`
  (`{"width", "height", "source", "nodes": [{"instance", "box": [x, y, w, h]}]}`, pixels of the png) it
  is the PhLynx screenshot, with a link over each node to that instance's version page. Without them,
  the page draws a diagram from the module array's connections (Mermaid), each node linked the same way;
- a table of its instances: module type and version (linked to the version page; a supermodule instance
  lists its submodules, each linked), parameterisation, inputs and outputs;
- its connections, that set's values per instance (collapsible; with a note when its calibration workflow is stale), and the system tests
  (run, invariants, equivalence) with their results and plots.

Links are relative, so the page works opened from disk and in the site. In the site, the pages of
another library's versions that a system model uses (e.g. this library's heart in another repo's model)
are built too, at their own library's paths. `system_page_test` (`tests/test_systems.py`, from
`physiome_modules_testing.suite.test_systems`, so a repo using physiome_modules_testing runs it too) builds every system model's
page and fails when one does not build, an instance is missing from it, a screenshot node names no
instance or lies outside the image, or the site index does not list it. `--zip PATH` zips the site
with a README.txt, to send.

## Supermodule versions

A supermodule version is a version whose config entry has `"module_format": "supermodule"`. It is
built from other versions, with internal connections only. It replaces the monolithic version of the
same module_type:

- **Config.** `"submodule_versions"` lists the versions it is built from, each
  `{"module_type", "module_subtype"}` once. It has no CellML or units file.
- **Module array.** `<module_type>_<version>_module_array.json` beside the config holds its instances
  (the submodules, named locally) and their internal connections: ordinary module-array records, each
  of one of the listed versions (every one of which is used), connecting only to siblings, and naming
  no `"parameterisation"`. libcuflynx reads and checks it (`load_supermodule_registry`); so do
  `Version.submodules` and `tests/test_structure.py`, which requires it beside every supermodule config.
- **Template.** Its default parameterisation (`parameterisations/default/default_parameters.json`)
  holds the values of its instances, nested under their names, and its globals under `"global"`:

  ```json
  {"schema_version": 1,
   "global": {"rho": {...}, "T": {...}, "l_eff": {...}},
   "lv": {"E_A": {"value": 366575000, "units": "J_per_m6", "data_reference": "Liang_2009_Table_2", "sourced": "yes"},
          ...},
   ...}
  ```

  A nested supermodule's instance holds values inside it (`"soma": {"i_M": {"rho_M": ...}}`), only where
  it overrides that supermodule's own template. This is the **template** of a new instance of the
  version: generation reads only its globals. `calibrate apply` writes it, so later instances start from
  the calibrated values. `Version.instance_parameters` reads it, and the structure test checks that each
  entry is an instance whose values are variables of its version (not its globals) and that its globals
  are declared (`supermodule.globals`).
- **A model's instances.** Each supermodule instance of a model has its values in the model's parameters
  file, under its name (`system_models/closed_loop_cvs/3compartment/parameterisations/default/default_parameters.json`:
  `"heart": {"lv": {"E_A": ...}, ...}`). They are written once from the version's template, with a
  nested supermodule's values written out in full (`SN` holds every soma and varicosity value,
  `SN/soma/i_M/rho_M`):

  ```
  cuflynx-upgrade supermodule-instances system_models/<category>/<model>/<model>_module_array.json --parameters system_models/<category>/<model>/parameterisations/default/default_parameters.json --module-library-dir modules --no-builtin-modules
  ```

  Generation refuses an instance the file has no entry for. The test harness writes a new instance's
  values into a version's test network each time it generates it, so a version is tested with its own
  template's values. `tests/test_structure.py` checks that each system model's supermodule instances have
  their entries.

| Supermodule version | Built from |
|---|---|
| `heart` `Argus2026_v01` | cardiac clock `Liang2009_v01`, four chambers (chamber `Liang2009NoVisco_v02`, whose vessel ports sum their flows), four valves `pp` (`heart/cardiac_clock`, `heart/chamber`, `heart/valve`) |
| `heart` `controlled_Argus2026_v01` | as `Argus2026_v01` with the controlled cardiac clock (`cardiac_clock` `controlled`, period set by a heart-period effector) |
| `heart` `nonstiff_Argus2026_v01` | as `controlled_Argus2026_v01` with linearised valves (`valve` `pp_linear`) |
| `cell/neuron` `sympathetic` | soma `sympathetic`, axon `sympathetic_monolithic_v01`, varicosity `sympathetic` |
| `cell/neuron/soma` `sympathetic` | membrane (`membrane_potential`), Na/K (`ion_concentrations`), Ca handling (`Ca_handling`), each version `SN_soma_Argus2026_v01`, and 15 `cell/ion_channels` versions |
| `cell/neuron/varicosity` `sympathetic` | membrane, Ca handling, NE release (`neurotransmitter_release`), each version `SN_varicosity_Argus2026_v01`, and channels |

The monolithic versions sit beside them. For example, `soma` also has `sympathetic_monolithic_v01`.

A model uses one record, e.g.
`{"name": "heart", "module_type": "heart", "module_subtype": "Argus2026_v01", "parameterisation": "default",
"per_submodule_inputs": {"ra": ["venous_svc"]}, "per_submodule_outputs": {"aov": ["aortic_root"]}}`.
- **Expansion.** libcuflynx expands the record: each submodule becomes `<name>__<submodule>`, and the
  model's parameters file under the instance (`<name>/<submodule>/<var>`; nested:
  `<name>/<submodule>/<its submodule>/<var>`) sets that submodule's parameters.
- **Precedence.** The model's parameters file wins, then the supermodule's parameterisation (its
  globals), then each submodule version's default parameterisation.
- **Where it lives.** Its `tests.yaml` has a `description`; its `verification_config.json` has a
  `supermodule` block. `globals` lists its global parameters. `equivalent` lists the system models
  it must reproduce: `system_models/closed_loop_cvs/3compartment` (heart `Argus2026_v01`) reproduces
  `obsolete_3compartment` (circulatory_autogen's flat heart `vp_Ca`), and
  `system_models/cellular/SN_simple_supermodules` reproduces `SN_simple`.

## External model versions

A version whose config entry has `"module_format": "external_api"` is a model that is not CellML,
for example a FEniCS PDE model. Generated as C++ (`model_type: cpp`), libcuflynx couples it to the
CellML modules it is connected to; see "Coupling to external models" in the circulatory_autogen
tutorial.
- **Files.** The model lives in `{module_type}_{version}_model.py`, a Python class named by the
  config's `api` block:
  `{"role": "provider", "transport": "python", "python": {"file": "<module_type>_<version>_model.py", "class": ...}}`.
  The CellML and units files are placeholders with no component, as for the C++ `FV1D_vessel`
  versions.
- **Exchange.** It exchanges its port variables with the connected CellML modules. Each one
  connected to a boundary condition of a CellML module is set by the model; each one connected
  to a computed variable is read by it.
- **Parameters.** Its constants come from its parameterisation, like any version's. A constant
  `coupling_dt` sets the coupling step for that parameterisation.
- **Tests.** `run_test` loads the model file and steps the class `run_steps` times with constant
  inputs (`run_inputs`, default 0). It is skipped when the model's own dependencies, e.g. dolfinx,
  are not installed. The CellML checks are not applicable. System models in
  `system_models/coupled` test it in use.

The FV 1D solver's parts are `external_api` too, with api blocks for libcuflynx's C++ 0D-1D
path instead of a Python class: `coupling/FV1D_vessel` (role consumer: what a 0D model exchanges
with a 1D vessel over named pipes), `coupling/FV1D_volume_sum` (a CellML placeholder with a
consumer api for the 1D volume) and `coupling/FV1D_solver` (role process: the 1D solver program
and its pipes, from which the C++ generator writes `coupler_config.json`). Their run_test
generates a 0D model coupled to a 1D vessel and compiles it.

| External model version | What it is |
|---|---|
| `transport/tissue_diffusion_FEniCS` `box_v01` | diffusion of one solute in a 3D box (FEniCSx), one exchange region per connected module through `capillary_to_flux_port`, the port of `tissue_diffusion_volume`; parameterisations `default` (tissue O2) and `NE_extracellular` |

**Coupled examples.** `system_models/coupled` is built by `tools/build_coupled_examples.py` and
run by `tests/test_coupled_systems.py` (`make coupled`). It has capillaries (`capillary` +
`GE_capillary`) and a sympathetic neuron (varicosity `NEexchange_v01`), each paired with the
tissue as either the FEniCS model or a finite-volume grid of `tissue_diffusion_volume` cells.
The tests compare the two variants and record run times in each FEniCS model's
`results/coupled_comparison.json`. Each comparison is also a result of the coupled_validation_test
of the versions whose spec lists the model in `coupled_systems` (the FEniCS model and the
varicosity), with heatmaps of the box's mid-plane at a few times (`plots/coupled_*.png`).

## What runs

**Per version** (`tests/test_modules.py`, ids `<module_type>/<version>`), at the default
parameterisation's parameters. Every version runs them, component or supermodule:

| Test | Checks |
|---|---|
| `run_test` | generates the version alone (or in its spec's `harness` network) and simulates it; every output finite |
| `verification_test_invariants` | the spec's invariants hold at the run parameters |
| `verification_test_BC` | each boundary condition / constant swept over its tested range; runs finite, invariants hold. Points outside a valid range are skipped; failures are classified and a solver setting recommended (below) |
| `verification_test_timestep` | fixed-step integration converges at the scheme's order and matches CVODE (N/A for a version driven by a `protocol`, below) |
| `verification_test_rhs` | the generated right-hand side equals the spec's `rhs_reference` values at its points (N/A without one); runs for unreviewed versions too |
| `stability_test` | the solver/tolerance/step matrix; the declared-supported configurations work |
| `phlynx_export_test`, `cuflynx_simulate_test`, `phlynx_equivalence_test` | the PhLynx → CUFLynx pipeline (`tests/test_phlynx.py`) |
| `supermodule_structure_test`, `supermodule_equivalence_test` | supermodule versions, in addition to the above |
| `data_sources_test` | every calibration and validation data item has a source ("Data sources" above); no model run |

**Supermodule versions** run the same verification and validation tests as a component. The
supermodule is generated alone as the vessel `mod`: libcuflynx expands it into `mod__<submodule>`
(nested supermodules: `mod__<submodule>__<subsubmodule>`), and its parameters are those of the
flattened model: the supermodule's own parameterisation, a new instance's values (a copy of the version's template, under `mod` in the test network's parameters file), its submodules' default parameterisations, and the boundary
conditions no internal connection closes. In the spec (`run_parameters`, `bc_sweep`, `validation`)
a submodule's parameter is named as in the supermodule's parameterisation, `<submodule path>/<var>` (e.g.
`membrane/I_in`, or `soma/membrane/I_in` in `neuron/sympathetic`); globals keep their names. The
default `outputs` are every state of the model (`mod__<submodule>/<var>`). The default BC sweep
(`bc_sweep.sweep: globals_and_bcs`) varies only what the supermodule adds: its global constants and
those open boundary conditions, plus any `bc_sweep.extra_parameters`. Each submodule's own parameters
are swept in that submodule version's own tests (soma `sympathetic` has 133 parameters; sweeping them
all again would repeat the submodules' sweeps at many times the run time). `bc_sweep.sweep: all`
sweeps every parameter of the flattened model. PhLynx has no supermodule support, so a supermodule
version's `phlynx_export_test` fails (an `expected_failures` known issue in its tests.yaml) and the
other two pipeline tests are skipped.

**Per parameterisation** (ids `<module_type>/<version>/<parameterisation>`), for whatever data it has:

| Test | Checks |
|---|---|
| `validation_test_baseline` | the model at the parameterisation's parameters against its baseline data (a CSV, or an obs_data run through its protocol) or scalar targets |
| `validation_test_calibrate` | calibrates to `<p>_obs_data.json` with libcuflynx, predicts the held-out data (the obs_data's `prediction_items` that carry a value), and writes the calibrated files |

How the boundary-condition sweep treats impossible values and failures:
- **Valid ranges.** A sweep value outside its parameter's valid range is not run; it is listed as
  "skipped: outside the valid range". The valid range is `bc_sweep.bounds[param]` when given. Without
  one, two generic rules apply: a dimensionless `<x>_init` whose state `x` an invariant keeps in
  [0, 1] (the invariant has both `x >= 0` or `x >= -eps` and `x <= 1` or `x <= 1 + eps`, eps up to
  1e-3) is a gate initial value and lies in [0, 1]; a concentration, amount, volume, conductance,
  capacitance, resistance, time or temperature (by its units) with a non-negative value stays >= 0.
  A point that breaks a `bc_sweep.constraints` relation (e.g. `B_Ca_init < B_Ca_total`) is skipped too.
  The report's tested range and the joint risk analysis use the clipped range.
- **Failure classes.** A failed run is rerun once with a tight reference: the reference tolerances
  (`reference_solver_info`, default rtol 1e-10) with MaximumStep dt/10. If the reference fails too it
  is a **parameter** failure (the model breaks there), and the test fails. If it passes it is a
  **numerical** failure (the version's `solver_info` is inadequate there). An invariant violation's size
  relative to `atol + rtol*|bound|` is recorded as a hint.
- **Recommended settings.** For numerical failures the test searches CVODE settings: the configurations
  the stability test found working plus a ladder of rtol 1e-6/1e-8/1e-10 by MaximumStep none/1e-4/1e-5,
  keeping only those at least as strict as the version's and accurate at the nominal point. They are
  ordered by measured run time, and a binary search finds the cheapest that passes the hard points (the
  numerical failures, the nominal point and each parameter's extremes, up to 10) within the stability
  test's `tol` of the reference. The winner is confirmed over every sweep point. Runs predicted over
  20 s per state variable are not made. The test passes when there are no parameter failures and every
  numerical failure passes with the recommended settings; the report shows the recommendation (settings,
  mean run time, failures n/N), which you may adopt into the version's `solver_info`.

**The report's test overview has the same columns for every version**, component or supermodule,
in this order: Reviewed, Run, Invariants, BC sweep, Timestep, RHS reference, Stability, Calibration (the version's),
PhLynx export, CUFLynx simulate, PhLynx equivalence, Supermodule structure, Supermodule reproduces,
Coupled; then the parameterisation columns Baseline, Calibrate and CUFLynx archive. The module_type
page uses the same layout, and the status counts count every cell.
- **Rows.** The first two columns are headings (tinted): Version and Parameterisation. A version's
  first row is the version with its **default parameterisation** (the one the version tests run with),
  filled in every column. Each other parameterisation follows in a row of its own, filled only in the
  parameterisation columns; the version's columns (Run, Timestep, ...) aren't repeated.

A cell shows:
- **N/A** when the test doesn't apply to the version, with the reason (hover the cell; the reasons
  are also listed under the overview). For example a C++ version's simulation tests, or a supermodule
  with no `supermodule.equivalent`.
- **Not run** (grey) when the test applies but has no result yet.
- Passed only when the test ran and passed. A test is never shown as passing because it didn't run.
- **Partial** (blue) when the test ran and its result is usable but short of the full criterion, e.g.
  the time-step test when the solutions converge monotonically and agree with CVODE but slower than
  the scheme's order (a piecewise right-hand side). It isn't a failure: CI passes it with a warning.
  The status counts list it separately.
- **Known issue** for a failure listed in the spec's `expected_failures` (it counts as failed).
- **Supermodule columns of a component.** A component (not a supermodule) used as a submodule of
  supermodule versions shows their Supermodule structure and Supermodule reproduces results: **Pass
  in super** when all of them pass, **Fail in super** when any fails (linked to them); N/A when no
  supermodule version uses it, or (reproduces) when none of those has a system model to reproduce.

Status rules (decided in the Lotka_Volterra review, 2026-10-01):
- A parameterisation without obs_data has calibration **not applicable** ("no calibration data in
  this parameterisation"); likewise a parameterisation without baseline data has the baseline not
  applicable. The parameterisation stays usable in models.
- The version's **Calibration** column in the report's test overview fails when **no
  parameterisation** has calibration data, fails when any parameterisation's calibration fails, and passes when they all pass.
- **Calibration in a supermodule.** A version with no calibration data of its own that is a submodule
  of one or more supermodule versions (e.g. `membrane_potential/SN_soma_Argus2026_v01`, which can't be validated alone) is
  calibrated as part of them. Its Calibration column shows **Pass in super** when any of those
  supermodules' calibration passes, and **Fail in super** when none does; a supermodule with no
  calibration data counts as failed. The rule applies transitively: an ion channel takes its status
  from `soma/sympathetic`, which (with no data of its own) takes it from `neuron/sympathetic`. The cell
  and the test entry link to the supermodule versions. A version with calibration data of its own keeps
  its own result. `calibration_in_supermodule: false` in tests.yaml opts a version out (the plain rule).
  In the status counts, Pass in super counts as passed and Fail in super as failed.
- A check blocked by an external release (e.g. the released CUFLynx is too old for a feature) is a
  **failure with a known issue** (`expected_failures`), not not-applicable.
- In the stability matrix a configuration that is too inaccurate at a step (e.g. explicit Euler at a
  coarse dt) is shown as not working at that step; the test fails only if a declared-supported
  configuration fails.
- The stability matrix keeps the test under 10 minutes: each run is stopped at its time limit and
  shown as not working there (an explicit solver on a stiff model can need hours at a tiny step),
  and families the total budget does not reach are shown as skipped.

What the version page shows besides the tests:
- **Contents.** A line of counts at the top: states (variables with a d/dt equation in the CellML),
  algebraic variables (defined by an algebraic equation), parameters / constants (config kinds `constant`
  and `global_constant`), boundary conditions, ports, equations and parameterisations. A supermodule adds its
  parts and nested levels, and its other counts are summed over all its parts. Each count links to its
  section and explains itself on hover; the module_type page shows them compactly per version.
- **Unit consistency** (informational, not a test column). `checks.unit_consistency` runs libcellml's unit
  checks on the version's CellML with its units file, without simulating: the Validator's units issues
  (undefined or invalid units) and the Analyser's `ANALYSER_UNITS` issues (equation sides or terms in
  units that are not equivalent, or an argument that should be dimensionless). Inputs are treated as
  constants for the check. Each issue is mapped to the equation (and the variable it defines). The result
  is `results/unit_consistency.json`; the report computes it when it is missing or older than the CellML,
  units or config. The page shows a "Unit consistency" block only when an equation fails (or libcellml
  could not check the equations, e.g. an undeclared variable), and the header gives the count.
- **Structure** (supermodule versions). A diagram of the parts (each linked to its version page) and their
  internal connections with the port types the configs connect, the modules outside that couple to a
  part (from the supermodule versions and system models that use this one, through
  `per_submodule_inputs` / `per_submodule_outputs`), and a table of the parts: version, parameterisation, ports,
  connections, the supermodule parameterisation's rows `<part>/<var>` that override the part, and the globals it
  shares. A collapsible tree lists every nested level. The diagram is drawn by mermaid (loaded from
  cdn.jsdelivr.net like MathJax); offline, its source text and the table remain.

The version's spec is described in the next section.

```bash
pytest tests/test_modules.py --module Lotka_Volterra          # a module_type
pytest tests/test_modules.py --module neuron                  # neuron and the module_types nested in it
pytest tests/test_modules.py --module cell                    # every module_type in a category
pytest tests/test_modules.py --component Lotka_Volterra/Lotka1925_v01    # one version (and its parameterisations)
pytest tests/test_modules.py --module Lotka_Volterra -m slow  # calibration
python -m physiome_modules_testing.report --module Lotka_Volterra          # Lotka_Volterra.html + the version pages
```

### Protocol-driven tests

A version whose inputs must vary in time (a valve driven by a prescribed pressure difference, a
channel under a voltage clamp) names an obs_data file as its `protocol` in the verification config,
relative to the version directory:

```json
"protocol": "parameterisations/default/valve_reversal_obs_data.json"
```

The file's `protocol_info` drives every simulation of the version tests. Its `pre_times` and
`sim_times` (one experiment, any number of sub-experiments) replace the spec's `pre_time` and
`sim_time`. Its `params_to_change` set an input in each sub-experiment to a number, or to the name
of a `protocol_traces` entry (`{t, values}`, linearly interpolated) or a `protocol_shapes` entry
(pacing events or a ramp). An input is named `mod/<variable>` (`<record>/<variable>` for a
test-network neighbour). libcuflynx's `ProtocolExecutor` runs it, with CVODE through Myokit.

```json
{
  "protocol_info": {
    "pre_times": [0.0],
    "sim_times": [[0.2]],
    "params_to_change": {"mod/u_in": [["dp_reversal"]]},
    "protocol_traces": {"dp_reversal": {"t": [0.0, 0.1, 0.2], "values": [12666, 12666, 8666]}}
  },
  "data_items": [],
  "prediction_items": []
}
```

- A trace's `t` counts from the start of its sub-experiment, and the first sub-experiment's from the
  start of the pre_time: libcuflynx's Myokit clock restarts at each sub-experiment. The logged time
  `t` starts at 0 after the pre_time.
- The inputs the protocol drives are added to the outputs, so invariants see them as they vary (e.g.
  `u_in - u_out`). They are left out of the BC sweep.
- The run, invariant, BC sweep and stability tests run the protocol. `run_parameters` and sweep values
  are set before it runs, and the protocol's inputs override them. A CSV or targets baseline of the
  version runs it too, at the protocol's times.
- `verification_test_timestep` is N/A, because the fixed-step integrator integrates the equations at
  constant parameters. The stability matrix runs its CVODE configurations only. Its solve_ivp and
  fixed-step families are listed as not run, because libcuflynx's solve_ivp helper does not take
  traces.

A baseline compares the model with an obs_data in the same way: `validation.<p>.baseline.obs_data`
names the file (relative to the version directory). The model, at the parameterisation's parameters
and the baseline's `parameters`, runs through that file's protocol, which may have several
experiments. The baseline then scores the file's `data_items` and the `prediction_items` that carry a
value, each on its `experiment_idx` and `subexperiment_idx`:
- a series item is sampled every `obs_dt` from its sub-experiment's start and scored by `metric`
  (`nrmse` by default, or `log_rmse`) against `threshold` (default 0.1). `nrmse` is the rms error over
  the item's data range, or over `nrmse_scale[<item>]` (in the item's unit) when the baseline gives one:
  e.g. a severe case whose small range would make digitisation error look large, scored relative to
  the normal case's range;
- a constant item takes its `operation` (libcuflynx's operation functions, with its
  `operation_kwargs`) over its sub-experiment, or the sub-experiment's final value, and passes when
  |model - value| <= `z_threshold` (default 2) x `std`.

An operation that refers to another item (`operation_kwargs` naming one) is not supported here.
Calibration uses `<p>_obs_data.json` (`calibrate`), not the baseline's file.

## The version spec: tests.yaml and verification_config.json

A version's spec is two files, merged into one spec when the tests run (the verification config
wins on the keys it owns):
- `<module_type>_<version>_verification_config.json` holds **what the checks run**. It is
  machine-read, pretty-printed JSON (indent 2) with its keys in the order of the table.
- `<module_type>_<version>_tests.yaml` holds **the review and record-keeping**, written by people.

Both files carry `module_type` and `version`, equal to the directory names. Any other key belongs in
exactly one file. A key in the wrong file, or a key in neither list, fails
`tests/test_structure.py` (the lists are `spec_keys` in `directory_schema.json`).

| Key | File | Meaning |
|---|---|---|
| `module_type`, `version` | both | the version's identity (the directory names) |
| `time_label` | verification_config | axis label for the time in plots (default `time [s]`) |
| `sim_time`, `pre_time`, `dt` | verification_config | simulated time, time run before logging, output interval [s] |
| `solver` | verification_config | libcuflynx solver for the runs (`CVODE_myokit`) |
| `solver_info` | verification_config | solver settings for the runs (`rtol`, `atol`, `MaximumStep`, ...) |
| `reference_solver_info` | verification_config | tolerances of the tight CVODE reference (timestep and stability tests) |
| `outputs` | verification_config | variables to log and check (`var`, or `vessel/var` for a harness neighbour); default: every `variable` of the config (a supermodule: every state, `mod__<submodule>/<var>`) |
| `protocol` | verification_config | an obs_data file, relative to the version directory, whose `protocol_info` (time-varying inputs from `protocol_traces` / `protocol_shapes`, sub-experiments) every run of the version follows (see Protocol-driven tests) |
| `run_parameters` | verification_config | `{parameter: value}`: the operating point of the run and invariant tests |
| `run_inputs` | verification_config | an external model's run_test: `{port variable: value}`, the constant inputs it is stepped with (default 0) |
| `coupled_systems` | verification_config | system models in `system_models/coupled` that use the version coupled to an external model; tests/test_coupled_systems.py records them as its coupled_validation_test (with heatmaps) |
| `run_steps` | verification_config | an external model's run_test: how many coupling steps to take (default 5) |
| `rest_check` | verification_config | `{sim_time, window, voltage, parameters, threshold, dt}`: a long run (e.g. 0 pA injected) that run_test reports, not a pass/fail gate: the spikes (upward crossings of `threshold` mV, default 0) of `voltage` and their rate in the last `window` s, in the message, metrics.rest_check and plots/rest.png |
| `periodic_steady_state` | verification_config | `{period, rtol}` (period in s, or a parameter's name, e.g. `T`; rtol default 1e-3): the model oscillates with this period and must reach periodic steady state before it is scored. Every calibration and baseline run that has a warm-up (`pre_time`) then checks that each scored output repeats over one more period (max change <= rtol x its range) and fails, naming the output, if it doesn't (e.g. a heart chamber in a loop whose arterial time constant is longer than the warm-up) |
| `harness` | verification_config | the test network: `module_array` rows `[name, module_subtype, module_type, inp, out, parameterisation]` (the version under test is `mod`) and `parameters` rows `[<vessel>/<var>, units, value, source]` for the neighbours; a parameterisation may have its own, `validation.<p>.harness` (same form), used for that parameterisation's model, calibration and archive instead (e.g. an experiment's set-up: `PMCA/Colegrove2000_v01` parameterisation `wanaverbecq2003_scg` puts the pump on the soma Ca handling with a Ca leak and a load, while the version's own tests run the pump alone) |
| `invariants` | verification_config | numpy expressions (`expr`, with `description` and `applies`) that must hold |
| `bc_sweep` | verification_config | the parameter sweep: `sweep` (`all`, a component's default: every boundary condition and constant; `bcs`: the boundary conditions; `globals_and_bcs`, a supermodule's default: its globals and open boundary conditions), `factors`, `points`, `ranges` (`[min, max]` or `{min, max, points, scale}` or `{values}`), `bounds` (`{param: [min, max]}`, `null` for no limit: the valid range; values outside it are skipped), `constraints` (numpy expressions of the parameters by variable name, e.g. `B_Ca_init < B_Ca_total`; a point that breaks one is skipped), `exclude`, `extra_parameters`, `plot_output`, `rationale` |
| `timestep` | verification_config | the convergence test: `scheme`, `dts`, `pre_time` (a warm-up before the compared window, default the spec's `pre_time`), `t_end`, `min_order`, `tol`, `cvode_tol`, `roundoff`, `wrapped`. Partial (not a failure) when the solutions converge monotonically and agree with CVODE but slower than the scheme's order or above `tol` (e.g. a piecewise right-hand side) |
| `rhs_reference` | verification_config | reference values of the right-hand side, e.g. from the code a module was written from: `source` (where they come from, with its commit), `states` (every state, by variable name), `parameters` (variable names set at each point), `observed` (other variables to compare, optional), `rtol`, `atol` (default 1e-12 each), and `points`, each `{t, states, parameters, rates, observed}` with values in those orders |
| `stability` | verification_config | the solver matrix: `supported` (must work), `cvode`, `solve_ivp`, `fixed_step`, `max_step_start`, `min_step`, `time_budget` (s a run may take: default 20 s per state, at most `max_run_seconds`, 60 s; a run still going is stopped), `total_time_budget` (s for all the matrix's runs, 420 s; families not reached are skipped), `t_end`, `tol` |
| `parameter_ranges` | verification_config | published parameter intervals, `{parameter: [lo, hi]}` (reported as validated values; usually inside a baseline block) |
| `validation` | verification_config | per parameterisation, `validation.<p>.harness` (the parameterisation's own test network, see `harness`) and `validation.<p>.baseline` / `.calibrate`: `status`, `source`, `source_kind` (`publication` default / `dataset` / `synthetic`; see Source figures), data references relative to the version directory (`data: parameterisations/<p>/<file>.csv`, `obs_data`, `params_for_id`; a baseline's `obs_data` is run through its protocol, see Protocol-driven tests), variables, targets, metric, threshold, optimiser settings |
| `reduction_method` | verification_config | how a version reduced from others was reduced: a listed method (`symbolic_steady_state`, `operator_inference`, `manual_term_removal`, `manual_term_grouping`), or `{"name": ..., "description": ...}` for another (see Reduced versions) |
| `reduced_from` | verification_config | the versions it was reduced from, each with how the two are compared: `module_type`, `version`, `description`, `parameterisation`, `reduced_parameterisation`, `compare`, `outputs`, `parameters`, `points`, `sweep`, `sim_time`, `pre_time`, `dt`, `rtol`, `atol`, `settled_rtol` (see Reduced versions) |
| `supermodule` | verification_config | supermodule versions: `globals` (parameters that name no submodule) and `equivalent` (system models it must reproduce: `model`, `reproduces`, `instance` (the supermodule's record name in `model`), `tol`, `solver_info`, `output_map`, `ignore`, and `wrapped` / `reciprocal` as in a system model's equivalence) |
| `reviewed` | tests | whether the version has been reviewed (unreviewed versions run in CI without blocking it) |
| `description` | tests | what the version is (supermodule versions) |
| `notes` | tests | notes on the version, shown in its report |
| `figures` | tests | figures of the module shown in its report: `[{"file": "bond_graph.svg", "caption": "..."}]`, files directly in the version's `figures/` (SVG, PNG or JPG; a bare file name is a figure with no caption, which the structure test reports). Every figure needs a caption: a figure with none tells a reader nothing. `figures/` stays flat, which keeps the structure check and the page simple |
| `skip` | tests | a reason not to run the version's tests |
| `known_issues` | tests | substrings of structure problems that are known (xfail) |
| `expected_failures` | tests | `{test: reason}`: known failures, recorded as failed and xfail in pytest. A parameterisation's test may be keyed `<test>[<parameterisation>]` (e.g. `validation_test_baseline[aov]`) so that only that parameterisation's failure is known; a bare `<test>` covers every parameterisation |
| `calibration_in_supermodule` | tests | `false`: the version's Calibration column uses the plain rule even when it has no calibration data and is a submodule of supermodule versions (default: derived from those supermodules, "Pass in super" / "Fail in super") |
| `reference_proposals` | tests | proposed parameter references (and values for TODO parameters), awaiting review |
| `review` | tests | the review: `summary`, `comment`, `questions`, `proposed_fixes`, `findings`. A review shared by several versions (a whole old module's review) is kept once, in `reviews/<name>_review.yaml` at the repo root, and `review:` gives that path instead |
| `review_scope` | tests | which versions a review copied from a whole old module covers |

## CUFLynx archives (.omex) per parameterisation

Every parameterisation can be opened in CUFLynx as one file: `parameterisations/<p>/<module_type>_<version>_<p>.omex`, a COMBINE archive.

The archive is **generated** from the files above by `make omex` (`tools/build_parameterisation_omex.py`; `physiome_modules_testing/omex.py`). It is never edited, and it isn't committed (it's gitignored). So there is only ever one place to change anything: the version's source (its CellML or its CellDL document: "Versions", "Sources"), config, units or verification config, or the parameterisation's parameters and data. Rebuild with `make omex MODULE=<module_type or category>`. CI builds the archives, and the version report links each parameterisation's archive for download.

What an archive holds, in this order:

| Member | What it is |
|---|---|
| `<module_type>_<version>_<p>.cellml` | **Master model** (marked in `manifest.xml`): the flattened model of the version's test network (the version alone, or its `harness` network) with this parameterisation's parameters, as libcuflynx generates it. This is what CUFLynx opens and simulates. |
| `<p>_obs_data.json` | The parameterisation's data, if it has any (CUFLynx's observations): calibration data, and held-out validation data as `prediction_items`. |
| `<p>_params_for_id.json` | The parameters to identify, if any (CUFLynx's calibration setup). |
| `<p>_parameters.json` | The parameterisation's parameters, unchanged. |
| `<p>_calibration.json`, `<p>_calibrated_parameters.json` | The calibration result, if the parameterisation has been calibrated (`validation_test_calibrate`): `_calibration.json` is an object with `calibrated_parameters` (and the cost and date), `_calibrated_parameters.json` the parameters with those values. |
| raw data files, `SOURCES.md` | The parameterisation's other files, unchanged. |
| `<module_type>_<version>_modules.cellml`, `_modules_config.json`, `_units.cellml` | The version's math, unchanged. |
| `<module_type>_<version>_verification_config.json` | The version's verification settings, in preparation for CUFLynx running them. |
| `<module_type>_<version>_<p>_module_array.json`, `_model_parameters.json` | The test network and the parameters file the model was generated from (with its supermodule instances' values). |
| `<module_type>_<version>_default_parameters.json` | A supermodule's template (its default parameterisation) when `<p>` is another, and its nested supermodules' templates. |

CUFLynx picks members by name: the first `.json` with "obs" in its name is the obs_data, and the params_for_id is the first `.csv` with "param" in its name, else the first `.json` with it (`<p>_parameters.json` has it too). So the study members come first, then the parameters, and the calibration result after them (its names hold "param"); the library has no `.csv` named "param", and CUFLynx recognises the calibration result by its names.

The version report's "Open in CUFLynx" link, beside each archive's download, opens it in the CUFLynx app as `cuflynx://open?url=<the archive's absolute URL, percent-encoded>`, the URL worked out by the page itself, so it works on the published site and from disk. It needs a CUFLynx that handles `cuflynx://` links.

A parameterisation with no obs_data or params_for_id still loads and simulates, but CUFLynx then tries other members in those roles and shows two harmless "could not read" notes. That limitation is noted for a future change.

`tests/test_parameterisation_omex.py` (`make omex-test`) loads every archive into a released CUFLynx and checks four things:
- CUFLynx takes the master model, the obs_data and the params_for_id;
- the run is finite;
- the outputs match libcuflynx's model of the same parameterisation within 1e-6;
- the version report shows this as the parameterisation's CUFLynx tick.

## Directory schema

`directory_schema.json` describes every level: `modules_root` (categories and top-level module_types),
`category`, `module_type` (its `versions` and nested module_types), `versions`,
`version`, `parameterisations`, `parameterisation`, `risk`, `plots`, `results`, and `system_models_root` / `system_category` /
`system_model`. For each level it gives the name pattern, the required and optional files (with
`{module_type}`, `{version}`, `{parameterisation}`, `{model}` placeholders) and the allowed subdirectories.
`spec_keys` lists which spec keys go in which file. Its `rules` list the cross-level rules:
- the version is the module_subtype, with one config entry;
- the spec keys each sit in their own file (tests.yaml or verification_config.json);
- the default parameterisation exists;
- a parameterisation is its obs_data_name;
- no directory name repeats (nested module_types included);
- no category is named like a module_type;
- a nested module_type is used only within its parent;
- where a module_type goes (placement and nesting);
- how versions are named (by source; vessels' port letters first; no `nn`);
- versions of one type may differ in their ports (documented in their notes);
- every system-model record (instance) names an existing version and parameterisation.

`tests/test_structure.py` walks `modules/` and `system_models/` and checks all of this. It also checks
each version's CellML, config and units, and validates the module configs, module arrays and parameters files
against the [physiome_schemas](https://github.com/physiomelinks/physiome_schemas) release pinned in
`physiome_modules_testing/data/physiome_schemas/pin.json` (obs_data files against libcuflynx's schema). To pin a
newer release: `python -m physiome_modules_testing.physiome_schemas update <tag>`.

`physiome_modules_testing/data/directory_schema.json` is a copy of this file, shipped with the package for repos
that use `physiome_modules_testing` without a schema of their own (`tests/test_paths.py` checks the two are
equal): change both together. Another repo's `modules/` is checked against its own
`directory_schema.json` when it has one (README.md, "Using physiome_modules_testing in another repository").

## Adding things

- **A new version** of an existing module_type: add
  `versions/<source>_vXX/` with the six files, one config entry (`module_subtype` = the directory name,
  `"default_parameterisation": "default"`, `"licence"` and `"creator"`), a component name no other version
  uses, and `parameterisations/default/default_parameters.json`. Then run `make structure` and
  `pytest tests/test_modules.py --component <module_type>/<source>_vXX`.
- **A data parameterisation**: add `parameterisations/<name>/` with `<name>_parameters.json`, the obs_data files
  (`"obs_data_name": "<name>"`), `<name>_params_for_id.json`, the raw data and `SOURCES.md`. Then add
  `validation.<name>` to the version's verification_config.json.
- **A new module_type**: first check that the mechanism has no type yet (a new cell's Ca handling is
  a version of `Ca_handling`, not a new type). Name it by its mechanism and put it in the most general
  category where the mechanism is meaningful; nest it only when it is an anatomical part of its
  parent (see "Placement and naming"). Then run `make manifests`.

### Worked example: a new version of an ion channel

This walks through every file for a small, illustrative case: a background Na⁺ current written as
channel density × single-channel conductance, from a (hypothetical) paper Smith 2020. Copy an
existing version as the starting point; here `i_b_Na/Paci2013_v01` and `i_leak_K/Argus2026_v01`.

**1. Version or parameterisation?** `i_b_Na/Paci2013_v01` already computes
`i_b_Na = g_b_Na (Vm - E_Na)`. If Smith 2020 only gives another `g_b_Na`, that is a
**parameterisation** of the existing version (step 6 alone). Here Smith 2020 gives a density and a
unitary conductance and the current in nA, `i_b_Na = A_mem rho_b_Na gamma_b_Na (V - E_Na)`:
different equations and units, so a **new version**, `Smith2020_v01`. A new module_type is only
for a mechanism that has none yet (a background Na⁺ current already has `i_b_Na`).

**2. The directory**, `modules/cell/ion_channels/i_b_Na/versions/Smith2020_v01/`:

```
i_b_Na_Smith2020_v01_modules.cellml           the equations (one component)
i_b_Na_Smith2020_v01_units.cellml             every unit the component uses
i_b_Na_Smith2020_v01_modules_config.json      one config entry
i_b_Na_Smith2020_v01_references.bib           every source cited
i_b_Na_Smith2020_v01_tests.yaml               review record (reviewed: false until reviewed)
i_b_Na_Smith2020_v01_verification_config.json what the checks run
parameterisations/default/default_parameters.json
```

**3. The CellML** (`component_type` = the component name, unique in the library):

```xml
<model name="i_b_Na_Smith2020_v01" xmlns="http://www.cellml.org/cellml/1.1#" xmlns:cellml="http://www.cellml.org/cellml/1.1#">
  <component name="i_b_Na_Smith2020">
    <variable name="t" public_interface="in" units="second"/>
    <variable name="V" public_interface="in" units="milliV"/>
    <variable name="E_Na" public_interface="in" units="milliV"/>
    <variable name="A_mem" public_interface="in" units="um2"/>
    <variable name="rho_b_Na" public_interface="in" units="per_um2"/>
    <variable name="gamma_b_Na" public_interface="in" units="picoS"/>
    <variable name="i_b_Na" public_interface="out" units="nanoA"/>
    <!-- i = A rho gamma (V - E): channels x unitary conductance x driving force (1e-6 uS/pS) -->
    <math xmlns="http://www.w3.org/1998/Math/MathML"> ... </math>
  </component>
</model>
```

**4. The config entry** (`_modules_config.json`, a list with exactly this one entry):

```json
[{"module_type": "i_b_Na", "module_subtype": "Smith2020_v01", "module_format": "cellml",
  "component_file": "i_b_Na_Smith2020_v01_modules.cellml", "component_type": "i_b_Na_Smith2020",
  "default_parameterisation": "default",
  "licence": "CC0-1.0", "creator": [],
  "required_citations": ["smith2020background"],
  "notes": "Built for: <cell type, species, temperature> (Smith 2020)",
  "entrance_ports": [], "exit_ports": [],
  "general_ports": [{"port_type": "membrane_voltage", "variables": ["V"]},
                    {"port_type": "Na_Nernst_potential", "variables": ["E_Na"]},
                    {"port_type": "membrane_current", "variables": ["i_b_Na"]},
                    {"port_type": "membrane_area", "variables": ["A_mem"]}],
  "variables_and_units": [["V", "milliV", "access", "boundary_condition"],
                          ["E_Na", "milliV", "access", "boundary_condition"],
                          ["A_mem", "um2", "access", "boundary_condition"],
                          ["rho_b_Na", "per_um2", "access", "constant"],
                          ["gamma_b_Na", "picoS", "access", "constant"],
                          ["i_b_Na", "nanoA", "access", "variable"]]}]
```

- `creator`: ask the version's owner; never guess (it stays `[]` until the review).
- `required_citations`: the papers the model is built on, as keys of the version's `.bib`
  (`<surname><year><firstword>`, lowercase); a best guess goes in `required_citations_uncertain`.
- Use the port types the neighbours already use (`membrane_voltage`, `membrane_area`, ...), so it
  connects in a soma without changes.

**5. The default parameterisation** (`parameterisations/default/default_parameters.json`): one
parameter per constant and boundary condition (globals under `"global"`), each with its source and
whether that source was checked:

```json
{"schema_version": 1,
 "rho_b_Na": {"value": 0.02, "units": "per_um2", "data_reference": "smith2020background; Table 2: 2 channels per 100 um^2 (= value)", "sourced": "yes"},
 "gamma_b_Na": {"value": 12, "units": "picoS", "data_reference": "smith2020background; Results, Fig. 3B: unitary conductance 12 pS (= value)", "sourced": "yes"},
 "V": {"value": -70, "units": "milliV", "data_reference": "definitional; clamp value when unconnected (the resting potential)", "sourced": "no"},
 "E_Na": {"value": 60, "units": "milliV", "data_reference": "definitional; Nernst potential at the soma's default Na concentrations (used when unconnected)", "sourced": "no"},
 "A_mem": {"value": 3000, "units": "um2", "data_reference": "definitional; the soma membrane area (in a soma it comes through the membrane_area port)", "sourced": "no"}}
```

`data_reference` is `<bibkey>; <where in the source>: <what it says> (= value)`, or
`definitional; ...` (follows from other values), or `unreferenced_placeholder; ...` (no source yet:
`sourced` no). Prefer primary sources to model papers that copied a value; write a large departure
from the literature in **bold** (`**...**`). A value fitted to data never comes from a hand
calculation: it comes from a calibration (step 6) and `python -m physiome_modules_testing.calibrate apply`.
A variable summed over a multi_port `"sum"` port is a boundary condition too, and its value here is
the one it has with nothing connected, usually 0 (`definitional; 0 when nothing is connected to
this sum: ...`); a model that connects the port sums its neighbours instead
(`tests/test_multiport_sum_outputs.py` checks every summed variable has one).

**6. A parameterisation from data** (optional): `parameterisations/<name>/` with
`<name>_parameters.json` (only the parameters that differ), the data (`<name>_obs_data.json`, its
`"obs_data_name": "<name>"`; build it from a CSV with `python -m physiome_modules_testing.calibrate from-csv`),
`<name>_params_for_id.json` when it is calibrated, and, for data read off a publication's figure,
`source_figures/` with the cropped screenshot and `source_figures.json` (shown beside the
validation plots; its `items` pairs each figure with the plots of the data items it holds, one overlaid plot when it holds several). Then a `validation.<name>` block in the verification config (`baseline` and/or
`calibrate`: the data, the outputs compared, the metric and threshold).

**7. The tests to run on it** (`_verification_config.json`): `outputs`, `run_parameters`,
`invariants` (numpy expressions that must hold, e.g. the current equals
`A_mem*rho_b_Na*gamma_b_Na*1e-6*(V - E_Na)`, and its sign follows `V - E_Na`), `bc_sweep` (ranges
and a rationale), `timestep` and `stability`. Copy a similar version's blocks and adjust; the spec
table above lists every key. `_tests.yaml` starts as `module_type`, `version`, `reviewed: false` and
`notes` (what it is and how it differs from the other versions).

**8. Check and look at it:**

```bash
make structure                                                     # layout, config <-> CellML, units, names
pytest tests/test_modules.py --component i_b_Na/Smith2020_v01      # V&V of the version and its parameterisations
python -m physiome_modules_testing.report --module i_b_Na                       # then open .../i_b_Na/versions/Smith2020_v01/*.html
make manifests                                                     # so PhLynx lists it
```

Read the version page: every parameter sourced or marked, every test passing or explained (a
known failure goes under `expected_failures` with its reason; never loosen a tolerance to pass).
In a pull request, CI runs the tests of the versions it changes. The version shows **Reviewed:
Failed** until it has been reviewed with its owner (tests.yaml `reviewed: true` and a `review`
record); until then CI runs only its quick tests.

`tools/restructure_to_versions.py` moved the old per-module layout into this one, driven by
`tools/restructure_map.yaml` (made by `tools/restructure_map.py`). The later move to nested
module_types (the category `cell/neurons` and `cardiac` replaced by the module_types `cell/neuron` and
`heart`, the alternative hearts made versions of `heart`) is not in that map. The 2026-10-06
restructure (mechanism types, source-named versions, no `nn`) is `tools/restructure_modules.py`, with
its old -> new map in `tools/restructure_modules_renames.json`.
