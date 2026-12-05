# Changelog

All notable changes to PixelFold are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project aims to
follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [6.0.0] (2026-12-04)

Pixelfold now checks co-folding and docking poses when no crystal structure
of the complex exists, as PoseBusters checks a docked pose, and agrees with
PoseBusters 0.6.5 on 99.0% to 100% of 1107 benchmark poses, check by check.
The command line is easier for an AI agent to drive (JSON from every report,
examples in every `--help`, an agent skill), a search shows its results in
under a second, and `render` draws images in Perilune. The version is major
because the viewer library's `Pose` holds its scores in `scores` in place of
five fields; `pixelfold-core` and `pixelfold-fetch` only gain API, though
`rin --analyze` and `--path` now refuse `--format graphml` and `tsv`.

### Added

- **Pose checks without a reference.** `pixelfold poses` without `--reference`
  checks co-folding and docking poses when no crystal structure of the complex
  exists, as PoseBusters checks a docked pose: clashes with the protein and
  cofactors, with metal and inorganic ions (on covalent radii, so a
  coordination bond is no clash) and with waters, each counted apart, and
  whether any protein lies within 5 A (`too_far`); bond lengths, bond angles,
  internal clashes and the flatness of aromatic rings and carbon double bonds
  against the bounds RDKit's distance geometry gives the ligand's own bonds (a
  port of RDKit 2024.09's bounds, aromaticity, conjugation and hybridisation
  rules, checked pair by pair against RDKit's matrix); and tetrahedral and E/Z
  stereochemistry against the Chemical Component Dictionary's ideal conformer
  of the ligand's component, fetched from RCSB and cached, only the centres
  and double bonds it labels R, S, E or Z counted. Poses rank by the checks
  they fail (one that could not be made counting as failed), then by the
  confidence AlphaFold 3 (`ranking_score`, the ligand chain's `chain_iptm`) or
  Boltz (`confidence_score`, `ligand_iptm`) wrote beside each model, then in
  the order given. A ligand the pose file does not define borrows the
  dictionary's entry only when its atoms match it, so a SMILES ligand that
  co-folding output names `LIG` is not taken for the dictionary's `LIG`. SD
  poses need `--receptor` and are checked on their own bond table, charges and
  hydrogens; with `--ligand CODE` they are named after that entry and their
  stereochemistry is checked too. A ligand with no dictionary code is checked
  against a SMILES string instead: the one AlphaFold 3 writes into its model
  (`_chem_comp.pdbx_smiles`) for a ligand it was given as SMILES, or
  `--smiles` for other tools' output and docked SD files; the string gives the
  bond orders, charges and hydrogens the geometry is bounded by and the
  stereochemistry it states, its atoms paired with the pose's by bond graph. A
  covalent ligand's bonds to the protein, which the pose file records in
  `_struct_conn` as wwPDB entries and AlphaFold 3 do, are not clashes. Over
  1107 poses of 54 benchmark ligands, the checks agree with PoseBusters 0.6.5
  on 99.0% to 100% of poses, check by check, and checked against each ligand's
  canonical SMILES instead, the stereochemistry agrees as well, and over 119
  poses of seven ligands kept beside their ions, cofactors and waters the
  distance checks agree on every pose (the README has the tables and the
  causes of every disagreement); `benchmarks/tools/Dockerfile.posebusters` and
  `compare_posebusters.py` reproduce it. With `--view` the ranking opens in
  the viewer, its table listing each pose's failed checks, clashes,
  stereochemistry and confidence, sortable by confidence or clashes, and every
  pose laid on the pocket of the best ranked, so stepping through samples from
  separate runs keeps the pocket still.
- **Saturated rings held flat.** Both modes of `poses` now make PoseBusters'
  non-aromatic ring non-flatness check: a cyclohexane, piperidine or
  morpholine ring (and their kin with a double bond or two) whose atoms all
  lie within 0.05 A of one plane is counted in `geometry.flat_rings`; with a
  reference, only rings the reference ligand holds puckered. It agrees with
  PoseBusters on every one of the 1107 benchmark poses.
- **SMILES strings and covalent links in `pixelfold-core`.**
  `pixelfold_core::smiles` reads a SMILES string, `stated::state` pairs one
  with a pose residue, `checks::stated` and `with_stated` define and check a
  ligand by it, `Dictionary::smiles` gives a file's `_chem_comp.pdbx_smiles`,
  and `ParsedStructure::links` with `pose::linked` turn a file's covalent
  bonds into the attachments a clash count excuses.
- **PoseBusters' distance checks in `pixelfold-core`.**
  `pixelfold_core::distances` counts a ligand's clashes with the protein and
  organic cofactors, with ions and with waters, and how near the protein
  comes (`Distances::too_far`).
- **Chemical component dictionary entries.** `pixelfold_fetch::fetch_ccd`
  downloads one from RCSB, and `pixelfold-core`'s `Component` reads an entry's
  charges, ideal coordinates, file order and R/S and E/Z labels; the checks
  are `pixelfold_core::checks` (`geometry`, `stereo`, `matching`,
  `ideal_reference`), and `sdf::Record::defined` lays an SD record in a
  receptor defined by its own bonds.
- **An agent skill.** `skills/pixelfold/SKILL.md` teaches an AI agent with a
  shell the usual workflows (ranking poses, ligand interactions, ensemble and
  multi-sample networks, per-residue reports, figures) and their traps; copy
  the folder into the agent's skills directory.
- **The JSON fields, documented.** `docs/json.md` describes every report's
  JSON, field by field, with its units.
- **A network's report and routes as JSON.** `rin --analyze --format json`
  lists every residue, the most central first, with its betweenness and
  whether it is a cut residue, and each component's residues;
  `rin --path FROM TO --format json` gives the route's residues and steps.
- **Examples in `--help`.** Every command's help ends with worked examples.
- **Images in Perilune.** `pixelfold render` draws to the terminal with the
  Kitty graphics protocol in Perilune (`TERM_PROGRAM=Perilune`), as it does
  in kitty, Ghostty and WezTerm. The viewer already found Kitty support there
  by querying the terminal.

### Changed

- **`poses --reference` is optional.** Without it the command checks poses on
  their own; `--reference-select` needs a reference.
- **The viewer library's pose scores.** `pixelfold_tui::Pose` holds its
  scores in `scores`, a `Scores::Compared` against a reference or a
  `Scores::Checked` on its own, in place of its `similarity`, `recovery`,
  `rmsd`, `inverted` and `lost` fields: a breaking change to the
  `pixelfold-tui` library.
- **`rin --analyze` and `--path` take only `--format json`.** The text report
  stays their default; `--format graphml` or `tsv` beside them, once ignored,
  is now an error.
- **Faster search and downloads.** The search pane (`pixelfold fetch`) asks
  RCSB for every result's title and date in one request, through the new
  `RCSBClient::fetch_entries_data`, rather than one request per result, so a
  search shows its results in about 0.75 s instead of 1.2 to 1.6 s.
  Downloads are decompressed and written as they arrive, so a large entry
  finishes close to its bare transfer time (3J3Q, 242 MB, about 0.3 s
  sooner), and one HTTP client serves a whole run, so each download after the
  first reuses its connection (10 to 20 ms for a small entry instead of 50 to
  70 ms). A download goes to a `.part` file renamed into place once complete,
  so an interrupted one never leaves a truncated file in the cache.

### Fixed

- **A residue name with an underscore in a selection.** `--select 'resn
  LIG_A'` and `--ligand LIG_A` were refused, though AlphaFold 3 names every
  ligand it was given as SMILES so.
- **Protein clashes count with PoseBusters' radii.** `poses` counted a
  ligand-protein clash below 0.75 of the pair's Bondi radii summed, where
  PoseBusters sums RDKit's, which are 0.03 to 0.05 A larger for nitrogen and
  oxygen; borderline clashes PoseBusters reports were missed, in both modes.
- **The interactive commands without a terminal.** The viewer, `poses --view`
  and `fetch` panicked when standard input or output was not a terminal, as in
  an agent's shell; they now say they need one and what to run instead.

## [5.0.0] (2026-11-01)

Pixelfold now scores docked poses from SD files, laid into the reference or a
receptor, and checks each pose's own geometry and its double bonds' E and Z as
PoseBusters does, against the reference ligand. `pixelfold rin` builds one
network over several files, such as a co-folding model's samples. The version
is major because the viewer library's `Pose` gains fields and `view_poses`
takes a receptor; `pixelfold-core` only gains API, though
`ParsedStructure::read` no longer prints its warnings, and the `poses` table
gains a `geometry` column.

### Added

- **Docked poses from SD files.** `pixelfold poses` takes `.sdf`, `.sd` and
  `.mol` files beside structure files, each record a pose, as docking programs
  such as DiffDock, Gnina and Vina (through Meeko) write them. A record holds
  the ligand alone, so it is laid into a receptor: by default the reference
  without its ligand, or the structure `--receptor` names, which is superposed
  on the reference's pocket like any pose and loses its own copies of the
  reference ligand, whose definitions give way to the reference's. An SD file
  names no atoms, so the ligand's heavy atoms are paired with the reference
  ligand's by bond graph, bond orders included, and take their names and
  chemical definitions, so a pose turned end for end is not credited with the
  reference's hydrogen bonds; a ligand whose bond orders agree in no pairing,
  as another tautomer's would not, is paired by its bonds alone with a warning,
  and a molecule that does not pair is scored untyped, with a warning.
  `--model N` picks one record, and `--view` draws docked poses in their
  receptor. Only the V2000 layout is read, gzipped (`.sdf.gz`, as Gnina writes
  it) or not. The library gains the `sdf` module and `Protein::without`.
- **One network over several files.** `pixelfold rin` takes several structure
  files and folds them into one network, each edge weighted by the share of
  models it is present in, as `--model all` does for the models of one file:
  co-folding models such as AlphaFold 3 and Boltz write each sample as its own
  file. Each file gives the model `--model` names, or every model with
  `--model all`, and `--min-frequency` applies. Residues are matched by chain,
  number and insertion code, so a file naming a polymer residue otherwise than
  the files before it is refused, as is one naming otherwise a ligand or water
  that both networks hold. `--mvsj` shows the first file. The library gains
  `rin::Ensemble::try_add` and `rin::Renamed`.
- **Pose geometry and E/Z double bonds.** `pixelfold poses` makes
  PoseBusters' checks of each pose's own geometry, with the reference ligand's
  geometry in place of RDKit's ideal one: bond lengths and angles more than a
  quarter off the reference's, atoms neither bonded nor sharing a neighbour
  that come within seven tenths of their lower bound (never further apart than
  the reference holds them), and aromatic rings and carbon double bonds more
  than 0.25 A from flat where the reference's are flat. A new `geometry`
  column names the checks a pose fails, with counts (an object of counts in
  JSON), and the viewer's pose table names them too. `inverted` now also names
  the reference's E and Z double bonds a pose turns the other way, read from
  its chemical definitions; without them, a warning says neither flatness nor
  E and Z is checked. The ranking is unchanged. The library gains
  `rmsd::RmsdReference::assess`, `rmsd::Assessment` and `rmsd::Geometry`.

### Changed

- **The parser prints nothing.** `ParsedStructure::read` gathers what it
  skipped and the identifiers too long for their fields into
  `ParsedStructure::warnings`, and the command line prints them, once per file
  where the truncation note used to repeat at every model built.
- **The viewer library's poses.** `pixelfold_tui::Pose` gains `docked` and
  `geometry`, and `view_poses` takes the receptor docked poses are laid into:
  a breaking change to the `pixelfold-tui` library.
- **The pose table's columns.** `poses` writes a `geometry` column between
  `inverted` and `lost`, and `inverted` may name double bonds beside
  stereocentres.

### Fixed

- **`--mvsj` showed the first model.** A MolViewSpec scene of `rin --model N`
  drew model 1 with model N's network, since Mol\* shows a file's first model
  unless told otherwise. The scene now shows the model `--model` names, and
  under `--model all` every model, overlaid, each with the network's residues
  picked out.
- **The model that failed under `--model all`.** `ss`, `sasa` and
  `interactions` now name the model a load error comes from, as `rin` does.
- **Parser warnings over the viewer.** A file's warnings, printed while the
  viewer held the terminal, landed on its drawing, and the note of a
  truncated identifier came again at every model or pose stepped to. The
  viewer now shows the shown file's warnings on a header line.

## [4.0.0] (2026-11-01)

Pixelfold now triages ligand poses: `pixelfold poses` ranks every model of the
pose files against a reference by the contacts its ligand keeps, its ligand
RMSD, its clashes and the stereocentres it inverts, and `--view` lays the
ranking out in a table under the structure, each pose drawn on the reference's
pocket. `pixelfold rin --model all` folds an ensemble into one network weighted
by how often each edge is present, and the viewer shows it. The version is
major only because `rin::Edge` and `rin::Network` gain a public `models` field:
code outside this workspace that builds either with a struct literal must set
it. Nothing is removed, and a single structure's network reports what it did in
3.0.0 plus `models` and `frequency`, both 1.

### Added

- **`pixelfold poses`**, ranking ligand poses against a reference by the
  contacts the ligand keeps: `pixelfold poses --reference crystal.cif --ligand
  STI pose_*.cif`. Every model of each pose file is a pose, so co-folding
  samples, docking output and an NMR ensemble all read the same way. A pose's
  fingerprint is the set of residues its ligand touches, each with the kind of
  interaction; each pose reports its contacts, those it shares with the
  reference, its recovery (the share of the reference's contacts it keeps), its
  Tanimoto similarity, its ligand RMSD, its clashes, the reference ligand's
  stereocentres it inverts and the contacts it lost, best first. The RMSD
  follows AlphaFold 3's protocol: the pose is superposed
  on the reference pocket's backbone (N, CA and C within 10 A of the ligand, on
  the chain holding the most), and the ligand's heavy atoms pair by name or, for
  output named otherwise, by bond graph, in the pairing closest in space that
  the bonds allow, so swapped equivalent atoms and reordered copies cost
  nothing. The same pairing checks chirality, PoseBusters-style but against the
  reference: a tetrahedral stereocentre of the reference ligand, one whose
  neighbours no symmetry of the bond graph exchanges, is inverted when the
  pose's atoms around it clearly turn the other way, a centre left flat not
  counting, and a symmetric ligand merely turned about, such as a meso
  compound, inverts nothing. A clash is a ligand-protein heavy-atom pair closer
  than 0.75 of their summed van der Waals radii, PoseBusters' default; a
  covalent ligand's bonds to the protein, read off the reference, are not
  clashes. A pose file without its ligand's chemical definitions, as co-folding
  output often is, borrows the reference's.
  Residues are matched with the reference's by aligning chain sequences, so a
  co-folding model numbered from 1 compares with a crystal structure in author
  numbering: of identical chains, as in a homodimer, the pairing that keeps the
  most reference contacts wins, a cofactor or an ion matches by component, and a
  pose of another protein is refused. `--reference-select` picks the reference's
  ligand apart from the poses', such as one copy of a ligand the reference holds
  several of; a pose holding several copies, as a homodimer's co-folding model
  does, is scored by the copy most like the reference's, named in a `copy`
  column. Water-mediated contacts are left out, since predicted poses carry no
  water. The library gains the `pose`, `numbering` and `rmsd` modules and
  `Dictionary::with_fallback`.
- **Interaction networks of an ensemble.** `pixelfold rin --model all` folds
  every model of a file, an NMR bundle or the frames of a trajectory, into one
  network whose edges are weighted by the fraction of models they are present
  in, the probabilistic network of RING 3.0. An edge's count and energy are
  summed over the models and its distance is the shortest in any; a residue
  takes the secondary structure most models give it. `--min-frequency F` keeps
  the edges present in at least that fraction of the models (the exact
  fraction, not the rounded one shown), so `--analyze` and `--path`, which read
  the network unweighted, can work on its consensus. The library gains
  `rin::Ensemble` (with `contacts`, how many models each residue pair
  interacts in by any kind) and `Network::frequency`.
- **The ensemble's network in the viewer.** For a multi-model file, `n` turns
  the network pane to the network of every model, each edge brightened by the
  share of models it is present in; pressing it again hides the edges in fewer
  than half of the models, then in fewer than nine in ten, then returns to the
  shown model's network. The network stays as `m` steps through the models,
  laid over each one's atoms, and a selected residue lists the residues it
  touches and in how many models, by any kind of interaction.
- **The pose table in the viewer.** `pixelfold poses ... --view` opens the
  viewer on the ranked poses instead of printing them: a table under the
  structure lists each pose's similarity, recovery, RMSD, clashes and inverted
  stereocentres, `o` sorts it by RMSD, clashes or inversions in turn, `p` hides
  it, and `m`/`M` or a click on a row draws a pose. Every pose is drawn
  superposed on the reference's pocket, so the camera stays put and only the
  ligand moves; a pose whose pocket cannot be matched is drawn as its file has
  it, and the table says so. The ligand is tinted magenta over a C-alpha trace,
  and the view first looks at it down the line of sight the trace blocks least,
  since a pocket hides it from most directions. The table's bottom border names
  what the pose drawn lacks: the contacts it loses and the centres it inverts.
  `f` frames the pose drawn and looks at its ligand again, a pose file gone
  since it was scored is stepped past and named, and the network pane follows
  the pose drawn. In the library,
  `rmsd::Superposition` and `RmsdReference::superposition` are public.

### Changed

- **Every network edge carries `models` and `frequency`**: how many of the
  network's models it is present in, and that as a fraction (to three places),
  both 1 for a single structure. They are the TSV's last two columns and JSON
  and GraphML edge attributes, and the JSON gains a top-level `models` count (a
  graph attribute in GraphML). In the library, `rin::Edge` and `rin::Network`
  each gain a public `models` field, so code that builds either with a struct
  literal must set it: a breaking change for `pixelfold-core`.

## [3.0.0] (2026-10-30)

Pixelfold now detects pi-hydrogen bonds, and the validation harness scores
them against RING 4.0. The version is major only because `InteractionKind`
gains a variant: code outside this workspace that matches on it exhaustively
needs a `PiHydrogenBond` arm or a wildcard. Nothing is removed, and every
existing interaction kind reports what it did in 2.1.0; residue networks gain
the new edges.

### Added

- **Pi-hydrogen bonds**, a new interaction kind (`pi-hydrogen-bond`): an N-H or
  O-H pointing into the face of an aromatic ring. PLIP has no such type, so the
  geometry is RING 4.0's: the donor within 4.3 A of the ring centre and within
  25 degrees of its axis, and the D-H...centre angle above 120 degrees. The
  donors are the hydrogen bond donors, and a rotatable hydrogen is turned toward
  the ring. The kind reaches every surface that lists interactions:
  `interactions` and `rin` (with `--type pi-hydrogen-bond`), their exports, and
  the network pane, where it is drawn as `π-H`. A donor bonds a residue once,
  through the nearer of a tryptophan's two rings where it sits over both. Its
  energy weight is 12.5 kJ/mol, after Levitt and Perutz's 3 kcal/mol. Against
  RING, now scored on eight types, it finds
  95 of RING's 97 pairs at a precision of 0.65 (F1 0.66); most of the extra
  pairs come from the rotatable hydrogens, which RING fixes at one torsion. The
  mean RING F1 moves from 0.729 to 0.721. `InteractionKind` gains a
  `PiHydrogenBond` variant, which breaks an exhaustive `match` on it outside
  this workspace.

## [2.1.0] (2026-10-30)

The Linux release binaries now start on RHEL and Rocky 8, the usual cluster
login node, and `pixelfold sasa` stops dropping modified residues. A water now
bridges two donors and two acceptors at most, as its lone pairs and hydrogens
allow. The validation harness gains RING 4.0 as a second interaction reference
and scores PLIP only on the ligands PLIP profiled. The library adds one method,
`Atom::is_polymer`, and removes nothing.

### Added

- **`Atom::is_polymer`** in `pixelfold-core`: whether an atom belongs to a
  polymer chain, decided by its entity, so modified residues written as HETATM
  records count. Without entity records it falls back to the record type.
- **Interaction agreement against RING 4.0**, the whole-structure reference
  beside PLIP's ligand sites. Its golden files cover all 205 benchmark entries
  and come from the public RING 4.0 web server
  (`benchmarks/tools/generate_ring.py`), since RING's standalone binary may not
  be passed on. Seven RING types map onto pixelfold's; van der Waals contacts,
  pi-hydrogen bonds and generic contacts have no counterpart and are left
  unscored. Pixelfold is scored only where RING looks: edges to water, and
  amino acids of one chain fewer than three positions apart, are left out.
  Per-type F1 runs from 0.32 (pi-stacking, where RING's wider window finds
  seven times as many) to 1.00 (disulfide), with a mean of 0.729, and
  `--check` now fails below 0.65 (`min_ring_f1`).

### Changed

- **The Linux binaries need glibc 2.28 instead of 2.34.** Both Linux targets
  now build inside a pinned manylinux_2_28 container rather than on the bare
  Ubuntu 22.04 runner, so the prebuilt `pixelfold` starts on RHEL/Rocky 8 and
  later. The macOS and Windows binaries and `cargo install` are unaffected.
- **A water bridges two donors and two acceptors at most.** A water accepts a
  hydrogen bond on each of its two lone pairs and donates one from each of its
  two hydrogens, but the geometric gates alone let one water in a crowded site
  bridge every donor near it to every acceptor near it. Where a water has more
  candidates than it can serve, `pixelfold interactions` and `pixelfold rin` now
  keep the bridges whose angle at the water is nearest tetrahedral. Against
  PLIP, water-bridge precision moves from 0.53 to 0.59 and recall from 0.87 to
  0.83, so F1 rises from 0.62 to 0.65 and the mean PLIP F1 from 0.828 to 0.832.
  RING scores no water bridges, so its numbers do not move.

### Fixed

- **`pixelfold sasa` left out modified residues.** Surface atoms were chosen by
  record type, so a selenomethionine or phosphoserine inside a chain, written as
  a HETATM record, was neither reported nor allowed to shield the residues
  beside it, which read too exposed: 3G5S's 14 MSE were missing, and `--select
  'resn MSE'` printed an empty table. The surface is now every heavy atom of a
  polymer entity (`Atom::is_polymer`); a file without entity records keeps the
  record-type rule. Selenium also had no radius of its own and took carbon's
  1.70 A; it now takes Bondi's 1.90 A. The FreeSASA golden files are
  regenerated on the same atom set, the 51 entries holding modified residues
  change, and 8A71's modified DNA is scored for the first time: SASA mean
  absolute error against FreeSASA moves from 4.93 to 4.77 A^2 over 203 entries.
- **The validation harness charged pixelfold for ligands PLIP never profiled.**
  It decided what a ligand was by the HETATM record, while PLIP leaves out
  modified residues of a chain and sets aside some crystallisation additives,
  so pixelfold's contacts to those counted as false positives. PLIP golden
  files now list the residues PLIP profiled, and only edges touching one of
  them are scored. Hydrogen-bond precision moves from 0.58 to 0.64 and
  water-bridge precision from 0.50 to 0.53; no recall changes. A golden file
  that fails to parse, or a ligand-scoped one whose interactions name a ligand
  it does not list, now stops the harness instead of skipping its entry, which
  had left the gates it feeds silently unchecked.

## [2.0.0] (2026-10-22)

The structure-IO milestone. PixelFold now reads structures through
`mmcif-model` and `mmcif-cif` instead of pdbtbx, and comparing the two readers
across the benchmark corpus turned up a string of numbering and conformer bugs,
fixed here. Multi-model files and biological assemblies become first-class:
pick a model or report on all of them, and build an assembly with each copy of
a chain named. Loading a large structure is about 30 times faster.

This is a major release because the library API changes. `Atom::residue_seq`
is signed and `Atom::chain_id` is an eight-byte `ChainId`; loading goes through
`parser::Load`; and `pixelfold-tui` and `pixelfold-core` now expose only what
the other crates use (see Removed). The command line keeps every option it had;
single-model output keeps its shape, with residues listed in label-chain order.

### Added

- **Biological assemblies**, built on request with `--assembly` (the primary
  assembly) or `--assembly=ID`, on every subcommand and in the viewer, where `u`
  switches between the deposited coordinates and the primary assembly. Copies
  of a chain are named `A`, `A-2`, `A-3`, with a ligand or water following its
  protein copy, so `select chain A-2` picks one copy and the residue network
  shows the interfaces between copies (6ZPA's hexamer, 7AEW's two copies of
  its asymmetric unit). Where the deposited coordinates hold more than one
  biological unit, the assembly keeps only its own chains. An unknown id is an
  error naming those the file declares; a legacy PDB file builds the assemblies
  its `REMARK 350` declares; and `rin --mvsj` refuses `--assembly`, since Mol*
  names copies by operator. Library users name what to build with
  `parser::Load` (model, assembly, altloc policy), which
  `ParsedStructure::protein`, `App::load_protein` and `pixelfold_tui::view`
  now take.
- **`--model N|all`**, a global option choosing which model of a multi-model
  file (an NMR ensemble, say) every subcommand and the viewer load; the first
  model remains the default, and an absent one is an error naming the models
  the file has. `select model N` now has something to match. `--model all`
  makes `ss`, `sasa` and `interactions` report every model, with a leading
  `model` column in the table and TSV and a `model` field in the JSON; output
  for a single model keeps its shape. A selection is then an error only when it
  matches nothing in any model. `rin`, `render` and the viewer work on one model
  at a time and refuse `all`.
- **Model stepping in the viewer**: `m` and `M` show the next and previous
  model, wrapping at either end, without re-reading the file. The camera stays
  put, the info bar names the model, and the selection and network pane start
  over for the new model's atoms. Library users read a file once with
  `parser::ParsedStructure` and build any model from it; `App::load_protein`
  and `pixelfold_tui::view` take the model to open.

### Changed

- **Chain ids hold eight bytes**, as `ChainId`, so a four-character author id
  keeps room for a copy number (`AAA-2`); atom names stay four.
- **Loading a large structure is about 30 times faster.** Secondary-structure
  assignment tried every pair of residues for a beta bridge; it now tries only
  the pairs within a step of some hydrogen bond's two ends, the only pairs a
  bridge pattern can match. On 1AON (58,870 atoms) the pass fell from 1.7 s to
  11 ms and the whole load from about 1.8 s to 60 ms, with every assignment
  across the benchmark corpus unchanged.
- **Element symbols are matched without allocating.** Radii, colours, metal
  tests and ligand atom typing upper-cased each symbol into a new string, on
  every atom and every frame; building a frame's scene for 1AON fell from
  2.4 ms to 0.6 ms.

- **Structures load through `mmcif-model` and `mmcif-cif`** in place of pdbtbx.
  One parse now serves the coordinates, the component definitions and the
  assembly records, so the hand-written CIF reader and the space-group retry are
  gone. Reports list residues in label-chain order (polymer chains, then
  ligands, then waters, as an mmCIF file writes them) rather than grouped by
  author chain, and an atom group lists its atoms in file order. Gzipped files
  and RCSB's numbered assembly files (`.pdb1`) still load, BinaryCIF (`.bcif`)
  loads too, and a file whose assembly or entity records cannot be read loads
  its coordinates with a warning instead of failing; a file whose extension
  names no structure format is refused. A missing B-factor is missing, shown as
  `n/a` and coloured grey, rather than read as 0.

### Removed

- **Most of `pixelfold-tui`'s public API.** It exposes `view`, `search` and
  `ViewProtocol`; `App`, its fields and methods, `RenderedFrame`, the picking
  helpers, and the `search` module are internal, and `DisplayMode` moves here
  from `pixelfold-core`.
- **`pixelfold-core` internals from the public API**: the `assembly`, `dssp`
  and `spatial` modules (`HBond` stays, re-exported), the interaction
  submodules (`aromatic`, `classify`, `connectivity`, `hydrogens`, `params`,
  `topology`) and `Charge`, the selection syntax tree (`Selection`, `Cmp`,
  `ResiRange`, `AtomSet::of`), `filter_altlocs`, and
  `Dictionary::from_block`, which took an `mmcif-cif` type. No `mmcif-*` type
  is part of the public API, so a future mmcif upgrade is not a breaking change.
- **Unused code**: `rin::HBondGraph` with its motifs and analysis,
  `load_protein_backbone`, `load_protein_ca_only`,
  `SecondaryStructure::color_256`, `params::GRID_CELL_SIZE`, and
  `Grid::within`.
- `App::residue_colors` in `pixelfold-tui`. It mapped a residue number to a
  secondary structure with no chain, and every atom already carries its own
  residue's secondary structure.

### Fixed

- **Backbone connections took another chain's colour.** In backbone mode a
  connection was coloured by the first residue anywhere in the structure with
  the same number, so in a multi-chain structure chain B's residue 10 showed
  chain A's residue 10 secondary structure. Each connection now takes its own
  residue's.
- **Modified residues were selected as ligands.** `protein` matched only the 20
  standard amino acid names and `ligand` any non-water, non-metal HETATM, so a
  selenomethionine or phosphotyrosine inside a chain was a ligand and not
  protein (3G5S's 14 MSE, 9I24's PTR, 8OW6's HYP). `protein`, `nucleic`,
  `ligand` and `water` now follow the file's entities, recorded on each atom as
  `Atom::molecule`; a free amino acid declared as a non-polymer stays a ligand.
  A file without entity records keeps the old name and record-type rules.
- **Hydrophobic contacts depended on atom order.** The reduction that keeps
  the closest contact per atom and residue ran from whichever side came first
  in the file, and the two directions can keep different numbers of contacts,
  so a residue network's summed energies followed atom order. It now runs from
  the ligand side, as PLIP's does, then from the earlier residue: in 1IEP,
  imatinib's contacts with Lys 271 count 2 instead of 1. Hydrophobic contacts,
  pi-stacking and disulfides list their sides in that order too. No residue
  pair gains or loses an interaction across the benchmark corpus, and the
  validation report is unchanged.
- **Residues differing only by insertion code were merged** in two places.
  Selecting an atom highlighted every residue with its chain and number, so
  clicking thrombin's `1A` lit up `1C`, `1B`, `1A` and `1` together; and
  `HBondGraph` made one node of them all, pooling their atoms and hydrogen
  bonds. Both now key a residue by chain, number and insertion code;
  `ResidueNode` carries `insertion_code` and `HBondGraph::get_node` takes it.
- **The default altloc policy kept the minor conformer** wherever a side chain
  was split and the backbone was not. pdbtbx copied the shared atoms into every
  conformer at a fraction of their occupancy, so the backbone vote always tied
  and the first label won: 76 residues across 18 of the 206 benchmark entries
  kept the less occupied side chain (1GCI SER 3 kept A at 0.47 over B at 0.53).
  Shared atoms now stay unlabelled at their own occupancy, `--altloc b` no
  longer drops the backbone of a residue modelled only in A, and `--altloc all`
  no longer reports shared atoms twice.
- **Negative residue numbers wrapped** to 4294967295 and up, so those residues
  printed wrong, could not be selected, and never matched a reference in
  `pixelfold-validate`. Residue numbers are signed, and `resi` takes negative
  numbers and ranges (`resi -5--1`).
- **Unknown atoms (UNX) were typed as uranium**, the element inferred from the
  name `UNK` because the `X` element could not be read. They keep element `X`.
- **A numeric-looking component id was rewritten** (`4E2` read as `400`), so the
  ligand printed under the wrong name. Component ids are kept verbatim.
- **A legacy PDB file's insertion-code residues were re-sorted**, so a chain
  numbered `1C, 1B, 1A, 1` (thrombin's light chain) was read as `1, 1A, 1B, 1C`,
  and secondary structure and the bond graph saw the wrong neighbours. The PDB
  and mmCIF files of one entry now give the same result (3PTB, 5JZY, 5LCE,
  6T3Q, 6T4A did not).
- **Two kinds of partial biological assembly went unflagged**: an asymmetric
  unit copied whole across separate generation records (7AEW) and a chain group
  placed by a crystal operator (3BOG). An assembly is now partial when it places
  a chain more than once or places its chains by different operators.

## [1.0.0] (2026-08-02)

The rendering and network milestone. The viewer stops drawing an approximation of
the structure and draws real pixels, through the same framebuffer path the new
headless `render` subcommand writes, and the residue interaction network becomes
a first-class linked view with its own analytics, energies, and filters. The
interaction geometry is untouched by this release, so the agreement figures
published for 0.6.0 stand as measured.

### Added

- **Z-buffered sphere-impostor rasteriser** (`render/src/raster.rs`). Each atom is
  a screen-space disc whose front-hemisphere depth is solved per pixel and depth
  tested, so there is no sort and no painter's-algorithm bleeding, and the surface
  normal falls out of the same solve for Lambert shading. It writes an RGBA8
  framebuffer carrying parallel depth and atom-id buffers, with depth-cue fog over
  distance. Everything renders through that one buffer: the interactive viewer,
  PNG export, and the tests.
- **Terminal graphics sinks** (`render/src/sink/`): the Kitty graphics protocol (a
  base64 PNG payload chunked at 4096 bytes), iTerm2's OSC 1337 inline image, and a
  truecolor upper-half-block fallback packing two vertical pixels per cell.
  `detect.rs` reads terminal capability and SSH from the environment and
  `to_terminal` dispatches on what it finds. The payload is a compressed PNG, so a
  remote session does not pay for raw pixels. Sixel is reachable in the
  interactive viewer through `ratatui-image` but not yet through `to_terminal`.
- **`render` subcommand**, space-filling spheres with no terminal UI involved.
  With `-o` it writes a PNG (1200x900 unless told otherwise); without one it emits
  a terminal graphics escape when standard output is a terminal, sized to the cell
  grid so half-block output cannot overflow it, or pipes a PNG when redirected. It
  takes `--width`/`--height`, `--color element|bfactor|ss`, `--backbone`,
  `--select`, `--radius-scale`, `--no-depth-cue`, `--slab FAR NEAR`, and
  `--protocol auto|kitty|iterm2|half-block`, and it errors when the selection
  leaves nothing to draw rather than writing an empty image.
- **Slab (clipping planes)**, a depth band that slices a dense structure open:
  `--slab FAR NEAR` headless, and in the viewer `k` to toggle, `[` and `]` to move
  the band through depth, `,` and `.` to narrow or widen it.
- **ID-buffer mouse picking.** The rasteriser records the source atom index at
  every pixel it wins, so a click reads the atom under it directly instead of
  hunting for the nearest projected centre. The last frame's buffer and image area
  are kept for exactly this.
- **Depth-aware overlay lines** (`render/src/overlay.rs`). Backbone connections and
  hydrogen bonds interpolate their endpoint depths against the rasteriser's own
  z-buffer, so a bond that passes behind an atom is hidden by it.
- **Golden-image regression test** over a fixed synthetic scene at a fixed camera,
  which needs no structure file and so runs in CI. It guards projection,
  occlusion, shading, depth cue, and the PNG encode together, with a per-channel
  tolerance and a changed-pixel budget so a rounding difference at a sphere rim
  does not fail the run.
- **Linked network pane** (`g`), the residue interaction network drawn beside the
  3D view. Selection is shared both ways, so clicking a node highlights that
  residue in the structure and picking an atom locates its node. Two layouts (`l`):
  a deterministic Fruchterman-Reingold force-directed layout
  (`core/src/rin/layout.rs`), which reads topology independent of orientation, and
  a spatial layout that projects every residue through the 3D camera, so the graph
  turns with the structure. Edges are coloured by interaction kind with a legend on
  the border; nodes are haloed by betweenness centrality so hubs stand out.
- **Network analytics** (`core/src/rin/analysis.rs`): connected components,
  betweenness centrality by Brandes, articulation points, and a breadth-first
  shortest path between two residues. `pixelfold rin --analyze` prints them as a
  structural report (components, hub residues by betweenness, cut residues)
  instead of exporting the graph, and `--path FROM TO` prints the shortest chain of
  interactions between two residues, or says they lie in different components.
- **Per-edge interaction energies** (`core/src/interactions/energy.rs`), one
  literature-sourced magnitude in kJ/mol per interaction kind with a primary
  citation for each, on the intrinsic single-contact basis RING's own weights use
  rather than gas-phase extremes or net folding free energy. Every network edge
  sums the contacts folded into it (weight times count) and carries that sum into
  node-link JSON, GraphML, and the TSV edge list, and the pane brightens edges by
  it on a log scale. The four kinds RING scores land inside these independently
  sourced ranges. Two values carry caveats stated at the table: the hydrophobic
  weight is per atom-atom contact, the scale detection works at, so an edge's many
  contacts sum to the per-residue-pair magnitude; and the disulfide is the covalent
  S-S bond energy, an order of magnitude above every non-covalent contact, so it is
  compressed at the display layer rather than distorted in the table.
- **Relative solvent accessibility.** `relative_sasa` divides per-residue area by
  Tien 2013's theoretical maximum. `pixelfold sasa` reports it as an `rsa` column
  beside the absolute area, and in the network pane `e` toggles node colouring
  between secondary structure and burial (per-node RSA, summed once on open from
  per-atom SASA), so the structural core and the solvent-facing surface separate at
  a glance.
- **Network filters**, both reflected in the pane title with a live count of
  visible edges: `t` steps the interaction-kind filter (all kinds, then each kind
  present in turn) and `y` the chain filter (all, intra-chain, or the inter-chain
  interface only). The energy intensity scale rescales to whatever remains visible,
  so a filtered view still spans its own range.
- **MolViewSpec export**: `pixelfold rin --mvsj` writes a `.mvsj` scene for Mol\*,
  the structure with the network's residues highlighted. A 4-character id resolves
  to its canonical RCSB mmCIF URL, which any Mol\* can fetch; a local path becomes
  a `file://` URL for a desktop or locally served viewer.
- The `rin` TSV edge list prints aligned fixed-width columns when it lands on a
  terminal and genuine tab-separated values when written to a file or a pipe, so
  reading it by eye and piping it into a script no longer trade against each other.
- `rust-toolchain.toml` and `rustfmt.toml` pin the toolchain and the 2024 style
  edition, so local formatting and CI cannot diverge by version.

### Changed

- The viewer draws the shared RGBA framebuffer, shown through `ratatui-image`
  (iTerm2, Kitty, or Sixel, with a half-block fallback), instead of the braille
  canvas it rendered to before. `pixelfold-tui` is split accordingly into `app`
  (event loop), `inputs` (keyboard and mouse), `render` (framebuffer build), and
  `ui` (per-frame layout), and the viewer's framebuffer is the same one `render`
  writes to a PNG.
- The network is built on a worker thread the first time the pane opens.
  Detection, layout, and the accessibility pass no longer freeze the event loop on
  a large structure; the pane shows a placeholder until the result arrives. The
  loop polls for it inside the 16 ms wait it already performs, so frame timing is
  unchanged.
- The interactive iTerm2 draw encodes each frame at the fastest compression
  (`to_png_bytes_fast`), roughly halving the per-frame cost. For a local terminal a
  larger payload is cheaper than the time spent shrinking it. Files written by
  `render` keep the default compression, where the trade runs the other way.
- The event loop drains every buffered event before drawing again, so a burst of
  key repeats advances the view once rather than once per event.
- The framebuffer is capped in its largest dimension and scaled to fill the image
  area, rather than always allocated at the full cell grid times font size.

### Removed

- Solvent-surface point generation: `SurfacePoint`,
  `SurfaceCalculator::calculate_surface`, and the Fibonacci-sphere distribution
  behind it. Nothing had drawn the points since the braille viewer, yet every load
  paid to build them. Per-atom Shrake-Rupley areas (`calculate_atom_sasa`) are
  untouched: they remain what `pixelfold sasa` reports, what the validation harness
  compares against FreeSASA, and what the network pane sums per residue for burial
  colouring.
- The `--no-surface` flag, on `pixelfold view` and on the bare-structure viewer
  path. It skipped a calculation that no longer happens.

### Fixed

- Mouse picking maps a click proportionally onto the framebuffer instead of
  through a fixed cell-to-pixel size. The framebuffer can be a lower resolution
  than its image area and the terminal scales it to fit, so the fixed mapping
  selected the wrong atom, or none, whenever the two disagreed.
- The headless CLI tests took their structures from the gitignored benchmark cache
  and skipped themselves when it was absent, so on a clean checkout, CI included,
  all 24 reported as passing without running the binary once. The fixtures
  (crambin, ubiquitin, thrombin) are now committed under `tests/fixtures` and a
  missing one is a hard failure.

## [0.6.0] (2026-07-24)

The interaction-engine milestone. PixelFold now computes non-covalent
interactions and a residue interaction network locally, and publishes their
agreement with reference implementations.

### Added

- **Non-covalent interaction engine** over the uniform spatial grid: hydrogen
  bonds, salt bridges, hydrophobic contacts, pi-stacking, pi-cation, halogen
  bonds, water bridges, metal coordination, and disulfides. Detection uses
  angular terms, not distance-only cutoffs, with thresholds derived from PLIP's
  source.
- **Ligand support**: the PDB Chemical Component Dictionary carried in a file is
  parsed for atom elements and covalent connectivity, and a bond graph derives
  atom typing for arbitrary components. Aromatic ring perception and polar
  hydrogen inference at pH 7.4.
- **Selection language** (a `nom` parser to an atom bitset): `chain`, `resi`,
  `resn`, `within X of <sel>`, `byres`, `protein`/`ligand`/`water`/`metal`, and
  boolean combinators, available on every subcommand through `--select`.
- **Headless CLI subcommands**: `interactions`, `rin`, `ss`, `sasa`, and
  `fetch`, alongside the `view` TUI. `interactions` writes table, TSV, or JSON;
  `rin` writes node-link JSON, GraphML (for Cytoscape and Gephi), or a TSV edge
  list.
- **Validation harness** (`pixelfold-validate`): per-entry comparison against
  DSSP 4, FreeSASA, and PLIP across a stratified 205-entry benchmark, a CI
  regression gate (`benchmarks/thresholds.toml`), and the README validation
  table. Reference goldens are produced by pinned Docker images under
  `benchmarks/tools/`.
- Cargo workspace split into `pixelfold-{core,render,fetch,tui,cli,validate}`;
  `core` carries no terminal or rendering dependencies.

### Validation

- Secondary structure (DSSP 4): Q3 97.1% over 194 entries; backbone H-bond edge
  F1 0.97 over 205.
- Solvent-accessible surface (FreeSASA): mean absolute error 4.93 A^2, median
  3.77, Pearson r 0.99 over 202 entries.
- Interactions (PLIP, 60 protein-ligand complexes, per-type F1): halogen-bond
  0.98, pi-stacking 0.92, hydrophobic 0.87, pi-cation 0.84, salt-bridge 0.83,
  metal-coordination 0.81, hydrogen-bond 0.65, water-bridge 0.59.

### Fixed

- Alternate locations resolve to one conformer per residue, chosen by backbone
  occupancy so a disordered sidechain never shifts the main chain. A residue is
  no longer left chimeric, and an atom the chosen conformer omits keeps its own
  copy rather than being dropped.
- Under `--altloc all`, interaction edges duplicated across conformers are
  collapsed to a single edge.
- Backbone hydrogen bonds are capped at the two most favourable per donor, as
  DSSP 4 records them.
- The PLIP golden generator takes each interaction's ligand from the
  interaction's own fields rather than the binding-site key, correcting metal
  residue attribution in the reference set.

### Known limitations

- RING 4.0, the whole-structure protein-protein reference, is a license-gated
  binary and is not generated here; the harness reads a golden of the same shape
  once one is available.
- Halogen-bond recall deliberately excludes organic fluorine (Auffinger et al.,
  2004); this is a documented divergence from PLIP, which counts it.
