# MemProtMD entry layout v1

One directory per experimental PDB entry. The entry manifest links five datasets. Each dataset owns its metadata, files and validation state. Paths are relative to the manifest that contains them.

```text
pdb/pdb_000022qe/
  metadata.json
  pdb_000022qe-molstar.jpeg        the entry's Mol* picture (1000 x 1000; tools/memprotmd-thumbnail)
  pdb_000022qe-molstar-thumb.jpeg  the same at 240 x 240, for tiles and icons
  input/22qe.cif
  input/pdb_000022qe-ready.pdb   MemProtMD's protein-only starting structure, unchanged (memprotmd-ready-publish.yml)
  mempro/                oriented.pdb, topology.json, metadata.json
  memprod/               deformed.pdb, Membrane_Data/, analysis/, metadata.json
  memprotmd/dppc/        structure.pdb, contacts/, analysis/, metadata.json
  ccd2md/dppc/           structure.pdb, topology/, parameters/, metadata.json
  ccd2md/physiological/  structure.pdb, topology/, parameters/, metadata.json
```

From this directory run the following with Python 3.9 or newer. Omit --cif to initialise a pending entry. The input must be a plain mmCIF with an unquoted or quoted single-line _entry.id matching the ID. Existing entries are never replaced.

```sh
python3 layout.py init 22qe --root staging --cif /path/to/22qe.cif
python3 layout.py check 22qe --root staging
python3 -m unittest -v
```

Only metadata, directories and optionally the exact deposited CIF are created. Coordinate names are targets for the website. Empty datasets start pending and should stay hidden. The classic DPPC self-assembly is independent. The two CCD2MD builds share the same planned MemPrO and MemPrOD predictions. Preserve the full deformation data needed for insertion, including leaflet or membrane-specific subfolders when applicable. A streamlined viewer PDB alone cannot replace those data. Actual prediction reuse requires a later CCD2MD change.

### Shared CCD2MD force field

The CHARMM36 force field that CCD2MD ships with each system (`topology/charmm36-ccd2md.ff/`, about 8 MB per build) is identical in almost every build, so publishing stores it once, outside the entries:

```text
ccd2md/forcefields/charmm36-ccd2md.ff-<id>/   forcefield.itp, ffbonded.itp, ffnonbonded.itp, cmap.itp, ...
```

`<id>` is the first 16 hex digits of the SHA-256 of the folder's file list (`path<TAB>sha256` per line, sorted), so a build whose force field differs gets its own folder. The published dataset's `metadata.json` leaves those files out of `files` and records them under `forcefield`: `path` (where topol.top expects them, `topology/charmm36-ccd2md.ff/`), `shared` (the folder above) and `files` (path, bytes and sha256 of each). To run a system, copy the shared folder to that path:

```sh
aws s3 cp --no-sign-request --recursive s3://memprotmd-data/ccd2md/forcefields/charmm36-ccd2md.ff-<id>/ topology/charmm36-ccd2md.ff/
```

Entries published before this change keep their own copy.

### Compressed objects

Published text files (`.pdb`, `.cif`, `.itp`, `.top`, `.mdp`, `.json`, `.tsv`, `.txt`, `.gro`) are stored gzipped and served with `Content-Encoding: gzip`, like the copy of Oxford's simulation files; `metadata.json` files stay plain. Browsers and Mol* unpack them on the fly; with curl add `--compressed`, and with the AWS CLI unpack after download (`gunzip -S ''` or `zcat`). Each object carries the unpacked file's size and SHA-256 as `x-amz-meta-bytes` and `x-amz-meta-sha256` (the values in `files`); its S3 checksum is that of the stored bytes. Entries published before this change are stored plain.

Record tool versions in software. Each files item contains path, bytes and lowercase hex sha256. For physiological systems record the preset, leaflet composition and localisation evidence. Leave uncertain assignments pending. The checker verifies layout and declared file integrity only. Independent scientific validation must precede marking a dataset validated.

This is a local staging format. S3 prefixes appear when actual objects are written. Do not sync the staging tree or publish pending manifests. Publish only verified deliverables, excluding raw trajectories, and publish the entry manifest last. The existing GitHub role covers ccd2md/ only. Switching storage to pdb/ requires a separate IAM change and workflow test. No existing collections or Mol* assets are moved.

## Proposed stack update

ccd2md-role-pdb.json is an optional replacement template for the existing MemProtMD-CCD2MD stack. Review the change set before applying. It retains ccd2md/ and extends the role to the PDB entry manifests, input CIFs, the MemProtMD ready.pdb (input/pdb_0000<id>-ready.pdb) and five dataset prefixes. It also covers the entry's two Mol* pictures (pdb_0000<id>-molstar.jpeg and pdb_0000<id>-molstar-thumb.jpeg, written by memprotmd-images-relocate.yml). It keeps conditional creation and grants no deletes. It does not create any S3 objects. Run Check CCD2MD S3 access on main to verify listing for pdb/pdb_000022qe/ and ccd2md/. This does not test object reads or writes. Create-only access also means an already published manifest cannot be edited in place. Use versioned manifests for later revisions.
