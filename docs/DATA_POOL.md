# Setup, tests and data: the same in every toolbox

Approved 2026-11-28; sections 3 to 5 revised 2026-11-30 after the rollout of
`PLAN_USER_DATA_LEAN_CI.md` (no toolbox setup downloads; the user provides the data);
sections 2 to 5 revised 2026-12-01 (every file stays as it was downloaded: no
unpacking, no renaming, no sorting); sections 1, 4 and 5 revised 2026-12-11 (one
`setup_<reponame>.m`, one `runTest_<reponame>.m`, and every function takes the absolute
path of its data: nothing looks a data folder up). This text is `docs/DATA_POOL.md` in
every toolbox repository, the same in each, followed by that toolbox's own product
table (section 6).

## 1. One root, named by the caller

All data of all toolboxes can live below one folder, the **pool**: each product is
stored once, in one folder, whichever toolbox documents it or reads it (sections 2
and 3). The pool is a layout, not a place the code knows:

- **Every function takes absolute paths.** A function that reads, lists, verifies or
  downloads data is given the absolute path of the folder it works on, and for a file
  either its absolute path or a bare file name that MATLAB finds on its path (`which`,
  the current folder included). Anything else - a name with a folder part, a folder
  named relative - is refused with an error (`<toolbox>:path:notAbsolute`), not
  resolved against the current folder.
- **No function looks a data folder up.** No environment variable and no preference is
  read by a function that works on data, and no setup stores a data location. A
  function that needs the pool root (one that composes file names from the layout of
  section 3, or a download function) takes it as `DataPool`, which is required.
- **One optional helper per toolbox**, `<toolbox>.dataPool()`, returns the absolute
  pool root for those who keep one: the `DataPool` argument if given, otherwise the
  environment variable **`DATAPOOL`**, otherwise an error that says how to set it. You
  call it yourself and pass the result on:
  `f = gracefoReading.poolFiles(product, day, DataPool=gracefoReading.dataPool())`.
- **Tests and CI** are the only other reader of `DATAPOOL`: `runTest_<reponame>` hands
  the folder of its `DataPool` option (or the variable) to the tests, which build
  absolute paths from it (section 5).

The preference `astrobayer/dataPool`, which setups wrote through 2026-12-10, is neither
written nor read. `READING_DATA_POOL`, `ORBITINTEGRATION_DATAPOOL`, `REF_DATA_POOL`,
`GEOMAP_DATA_POOL`, the hard-coded `E:\DATAPOOL` and the per-toolbox preferences
(`referenceSystem/dataFolder`, `shAnalysis/dataFolder`, `geoMap/DataFolder`) are not
read either.

To keep one pool on a machine, set a system environment variable once (Windows:
`setx DATAPOOL E:\DATAPOOL`, then restart MATLAB) and use the helper.

## 2. One folder per product, files as downloaded

A product folder is named after the **product**, never after a toolbox. Below it, the
folders are those of the upstream server, so that a download (by hand, `wget -r`, or a
toolbox's `downloadData`) lands where the readers look:

    <pool>/<Mission or source>/<Product>/<Release>/<yyyy>/

**Every file stays exactly as it was downloaded.** Nothing is unpacked, renamed or
sorted into sub-folders:

- upstream file names are kept unchanged;
- compressed files (`.gz`) stay compressed;
- archives (`.tgz`, `.tar.gz`, `.zip`) are kept as they are, in the folder they were
  downloaded to.

The readers open `.gz` files and archives themselves. What they extract from an archive
goes to `<pool>/cache/<toolbox>/<path of the archive below the pool>/` when the caller
named the pool (`DataPool`), is reused while the archive is unchanged, and is safe to
delete; without `DataPool`, or where the pool is not writable, it goes below `tempdir`
instead. Nothing a reader extracts is ever written into a product folder.

## 3. The product folders

| Folder below the pool | Content, as downloaded | Owner (documents it) | Also read by |
|---|---|---|---|
| `EOP/` | IERS `eopc04.1962-now` (EOP 20 C04), `finals2000A.all` | referenceSystem (`downloadData`) | NonGravForces, orbitintegration |
| `SPICE/` | NAIF kernels: de440s, de440, pck, moon, sb441, **gm_de440.tpc, de421.bsp** | referenceSystem (`downloadData`) | NonGravForces, orbitintegration |
| `SpaceWeather/` | SW-All.csv, `Dst/`, `F30/` | NonGravForces | orbitintegration |
| `IGRF/` | IGRF-14 coefficients | NonGravForces | |
| `CERES/EBAF/` | CERES EBAF fluxes | NonGravForces | |
| `EarthRadiationPressure/` | GROOPS Earth-radiation grids | NonGravForces | |
| `ModelSources/<model>/` | model source code (NRLMSISE-00, `nrlmsis2.1.tar.gz`, HWM14, DTM2020) | NonGravForces | |
| `GRACEFO/L1B/RL04/<yyyy>/` | GRACE-FO Level-1B, `gracefo_1B_<yyyy-mm-dd>_RL04.ascii.<noLRI\|LRI\|ACX\|ACX2>.tgz` | gracefoReading | timeSeriesPreparation, lgdToolbox, NonGravForces, orbitintegration, lsqvce |
| `GRACEFO/L1A/RL04/<yyyy>/` | GRACE-FO Level-1A, `gracefo_1A_<yyyy-mm-dd>_RL04.ascii.<noLRI\|LRI\|ACX2>.tgz` | gracefoReading | timeSeriesPreparation, lgdToolbox |
| `GRACEFO/LRI1B/AEI_v54/<yyyy>/` | AEI LRI1B v54, `<yyyy>-month<mm>_RL54_Level1B.tgz` | gracefoReading | orbitintegration |
| `GRACE/L1B/JPL/RL02/<yyyy>/` | GRACE Level-1B, `grace_1B_<yyyy-mm-dd>_02.tar.gz` | gracefoReading | timeSeriesPreparation |
| `AOD1B/<RL06\|RL07>/<yyyy>/` and `AOD1B/RL06/tides/` | 6-hourly AOD1B (`.asc.gz`) and its tide set | orbitintegration | |
| `ITSG/operational/<sat>/<product>/<yyyy>/` | TU Graz kinematic and reduced-dynamic orbits, attitude, non-conservative forces (`.txt.gz`) | NonGravForces | timeSeriesPreparation, gracefoReading, orbitintegration |
| `Swarm/DNSxPOD/<yyyy>/`, `TOLEOS/<dataset>/<yyyy>/` | thermospheric densities | NonGravForces | orbitintegration |
| `GravityField/` | everything gravity-field: `TN/`, `DDK/`, `static/` (all ICGEM static models), `series/<name>/` (ICGEM and ITSG series, `.gfc` files or the series archive as downloaded), `series/GAX/`, `loveNumbers/`, `mascon/`, `GravIS/` | shAnalysis | lgdToolbox, orbitintegration |
| `Tides/<model>/` | ocean and atmospheric tide models (`graz/<MODEL>.zip`, `desai/`, FES2014b, EOT11a) | orbitintegration | lgdToolbox |
| `ESAESM/` | ESA Earth System Model | by hand (no server) | lgdToolbox, orbitintegration |
| `COSTG/softwareComparison/` | the COST-G benchmark | orbitintegration | |
| `DEM/CopernicusGLO90/` | Copernicus GLO-90 tiles | lgdToolbox | |
| `ETOPO/2022/`, `NaturalEarth/` (`ne_10m_coastline.zip`), `GSHHG/2.3.7/` (`gshhg-bin-2.3.7.zip`) | relief and coastlines | geoMap | |
| `Fixtures/<toolbox>/` | test files that are not a public product (excerpts, a private repository's fixture tag) | that toolbox | |
| `cache/<toolbox>/` | derived and extracted files, safe to delete | that toolbox | |

Changes the revision of 2026-12-01 makes to today's folders (no fallback: an unpacked
copy is not read; download the product again or put the archive back):
- `GRACEFO/L1B/RL04/<yyyy>/<yyyy-mm-dd>/` (unpacked day folders) becomes the `.tgz`
  archives in `GRACEFO/L1B/RL04/<yyyy>/`; the same for `GRACEFO/L1A/RL04/` and
  `GRACE/L1B/JPL/RL02/` (`.tar.gz`). The checksum file is no longer renamed.
- AEI LRI1B release v52 (`GRACEFO/LRI1B/AEI_v52/`) is no longer read; release v54
  replaces it: `GRACEFO/LRI1B/AEI_v54/<yyyy>/`, one `<yyyy>-month<mm>_RL54_Level1B.tgz`
  per month, as AEI serves it.
- `Tides/graz/<MODEL>/` becomes `Tides/graz/<MODEL>.zip`.
- `NaturalEarth/ne_10m_coastline.*` and `GSHHG/2.3.7/gshhs_*.b` become the downloaded
  `.zip` archives in the same folders.
- `EOP/eopc04_20.1962-now` becomes `EOP/eopc04.1962-now`, the name the IERS serves.
- Every other file that had to be renamed or moved after the download keeps its
  upstream name and place (section 6 of the owner lists them).

No toolbox reads the folders the revision of 2026-11-30 replaced (`Ephemeris/spice/`,
`AOD/`, ...), and no setup moves files (the option `MovePool` is gone): move a product
to its folder yourself, or download it again.

## 4. One documenting toolbox per product

Each product is documented by exactly one toolbox, its owner: section 6 of that toolbox
names the source, the files, their format and the folder. A toolbox that reads
another's product points to the owner's section 6. No setup downloads anything. Four
toolboxes have a download function. It runs only when you call it, takes the absolute
path of the folder to fill as `DataPool` (required), and writes the files exactly as a
download by hand would (section 2): `referenceSystem.downloadData` (EOP, SPICE),
`shLowLevel.downloadData` (shAnalysis: the ITSG and ICGEM series, TN, DDK, GAX, GravIS,
the Love numbers and CSR's mascons into `GravityField/`), `NonGravForces.downloadData`
(NonGravForces' products) and `gracefoReading.downloadL1b` / `gracefoReading.downloadL1a` /
`gracefoReading.downloadItsg` (the GRACE-FO Level-1B and Level-1A archives from ISDC into
`GRACEFO/L1B/RL04/` and `GRACEFO/L1A/RL04/`, and TU Graz's daily orbit products into
`ITSG/operational/<sat>/<product>/<yyyy>/`).

## 5. One setup and one test entry point

Every repository has exactly two entry points in its root, named after the repository:

**`setup_<reponame>.m`** is the only setup. With no arguments it

1. checks the MATLAB release and the toolboxes this one needs (on the path, with a
   minimum version). A missing one is **never fetched or set up from here**: the setup
   stops with an error that names the repository to clone and the `setup_<reponame>.m`
   to run first;
2. puts the toolbox on the path and saves the path (`savepath`), so it is there in
   every later session. `Save=false` writes nothing to disk and lasts for the session;
   CI and the test entry point pass it;
3. builds everything it compiles (MEX gateways) and registers its documentation;
4. prints, for every product the toolbox reads, where to download it, which files, in
   which format, and the folder below a data folder of your choice where they are
   expected, as they are. Given `DataPool=<absolute folder>` it also prints whether
   each product is there. The folder is inspected only: it is not created and not
   stored.

A setup downloads nothing, creates no data folder and stores no data location. Missing
data never make it fail.

**`runTest_<reponame>.m`** is the only test entry point; a developer, `buildtool` and
the CI job call it. `runTest_<reponame>(tier)` runs one of two tiers:

- **`"fast"`** (the default), the development tier: the tests that secure correctness
  on small excerpts committed to the repository. It reads no data folder and no
  network, runs on every pull request, and the whole CI job stays within 5 to 8 minutes.
- **`"deep"`**: the fast tier plus the tests that read the full data (tag `realdata`)
  and the speed tests (tag `speed`). It runs only when you start it. The data folder is
  given as `DataPool=<absolute folder>` or, without it, by `DATAPOOL`. A test whose data
  are absent is filtered as Incomplete, with a message that says which file is missing
  and where it comes from; missing data never fail a test.

It calls `setup_<reponame>('Save', false)`, restores the path it found, and with
`Exit=true` ends a batch MATLAB with the status of the run.

## 6. This toolbox's products

odeSuite reads and writes no data.

It owns no product, reads no product, and has no test data outside the
repository: every reference value its tests use is computed or stored in
`tests/`. What sections 1 to 5 ask of a toolbox that handles data therefore has
no counterpart here, and that is stated rather than left to be noticed:

| Section | In odeSuite (0.14.0, decision D-329) |
|---|---|
| 1, absolute paths | No function takes a data file or a data folder, so there is no `<toolbox>:path:notAbsolute` and no `gjToolbox.dataPool()`. Nothing reads `DATAPOOL` or a preference. |
| 4, downloads | None. |
| 5, `setup_odeSuite` | Steps 1 to 3 as written: it checks the MATLAB release and the toolboxes it needs (none; the check is tested on stub rows), sets and saves the path (`Save=false` for CI and tests), builds the native kernel when it is stale (`Build`) and registers the documentation. Step 4 is one line, `data : none`; there is no `DataPool` option. The release check runs after the path is set, because the release floor lives in `gjToolbox.versionInfo`, and before `savepath`. |
| 5, `runTest_odeSuite` | `runTest_odeSuite(tier)`: `"fast"` (default) is every deterministic tag, `"deep"` adds the tag `speed`. There is no `realdata` tag and no `DataPool` option. It calls `setup_odeSuite('Save', false, ...)`, restores the path it found, writes `tests/last_run.txt`, and with `Exit=true` ends MATLAB with status 0 for a green gate and 1 otherwise. Its other options (`Suite`, `Name`, `Tag`, `LogFile`, `Strict`, `Label`, `AllowIncomplete`) narrow or label the same run. |

### 6.1 What changed in 0.14.0

| Before | Since 0.14.0 |
|---|---|
| `gjToolboxSetup(...)` | `setup_odeSuite(...)`, same options and outputs; the report has a `Needs` field; the repository root is put on the path too |
| `run_gjToolbox(...)` in `tests/` | `runTest_odeSuite(tier, ...)` in the root |
| `run_gjToolbox("Full", true)` | `runTest_odeSuite("deep")`; `Full` is not an option any more |
| `buildtool testFull` | `buildtool testDeep` |
| CI dispatch input `tier = speed` | `tier = deep` |
| the runner added `toolbox/` and `tools/` to the path and left them there | it calls the setup with `Save=false` and restores the path it found |

The old names were removed without aliases.
