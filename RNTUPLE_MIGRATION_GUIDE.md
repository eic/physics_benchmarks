# RNTuple Migration Guide

This guide provides instructions for migrating physics benchmarks from TTree to RNTuple format.

## Overview

RNTuple is ROOT's next-generation columnar storage format, offering improved performance and better compression compared to TTree. This guide covers the necessary changes to migrate benchmark analysis code and Snakemake workflows.

## Table of Contents

1. [Prerequisites](#prerequisites)
2. [Simulation and Reconstruction Changes](#simulation-and-reconstruction-changes)
3. [Analysis Code Migration](#analysis-code-migration)
4. [Snakefile Updates](#snakefile-updates)
5. [Common Migration Patterns](#common-migration-patterns)
6. [Troubleshooting](#troubleshooting)

## Prerequisites

- ROOT 6.28 or later (RNTuple support)
- EICrecon with podio RNTuple backend support
- Updated EDM4eic/EDM4hep with RNTuple support

## Simulation and Reconstruction Changes

### EICrecon Output Configuration

To enable RNTuple output from eicrecon, use the podio backend configuration:

```bash
# Old TTree format (default)
eicrecon input.edm4hep.root -Ppodio:output_file=output.edm4eic.root

# New RNTuple format
eicrecon input.edm4hep.root -Ppodio:output_file=output.edm4eic.rnt.root -Ppodio:output_backend=rntuple
```

**Note:** Use `.rnt.root` extension for RNTuple files to distinguish them from TTree `.root` files.

### File Naming Convention

To distinguish RNTuple files from TTree files, use `.rnt.root` extension:

```
# TTree format
pythia8NCDIS_10x100_minQ2=1.edm4eic.root

# RNTuple format
pythia8NCDIS_10x100_minQ2=1.edm4eic.rnt.root
```

## Analysis Code Migration

### Recommended: format-agnostic `ROOT::RDataFrame`

Benchmarks cannot stop reading TTree files. The simulation campaign outputs that the
`*_campaign_reco_get` rules fetch over XRootD are TTree (`*.eicrecon.tree.edm4eic.root`),
and only locally produced reconstruction moves to RNTuple. Prefer an analysis that reads
either backend over one that is tied to RNTuple.

`ROOT::RDataFrame` opens the podio `events` dataset from both backends, and the column
names are the same in both, so one code path covers `.edm4eic.root` and
`.edm4eic.rnt.root`:

```cpp
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>

ROOT::RDataFrame df("events", rec_file);

df.Foreach(
    [&](const ROOT::RVec<int>& mc_pdg, const ROOT::RVec<double>& mc_px) {
      for (std::size_t i = 0; i < mc_pdg.size(); ++i) {
        // ... same body as the TTreeReader loop
      }
    },
    {"MCParticles.PDG", "MCParticles.momentum.x"});
```

Converting an existing `TTreeReader` loop is mechanical:

| `TTreeReader` | `RDataFrame::Foreach` |
|---------------|-----------------------|
| `TTreeReaderArray<T> a = {r, "C.m"};` | lambda parameter `const ROOT::RVec<T>& a`, with `"C.m"` in the column list |
| `while (r.Next()) { ... }` | `df.Foreach([&](...) { ... }, {...});` |
| `a.GetSize()` | `a.size()` |
| `continue;` to skip an event | `return;` |
| `TChain::Add()` over several files | pass a vector of file names to the `RDataFrame` constructor |

The lambda parameters must be listed in the same order as the column names, and their
types must match the column types exactly (`RVec<float>` and `RVec<double>` are not
interchangeable).

Two things to watch for.

**Relations are not data members.** A link or a relation is stored as its own collection,
so `ReconstructedChargedParticleLinks.from` is not a column; the index lives in
`_ReconstructedChargedParticleLinks_from.index` (type `int`). `TTreeReader` reports the
missing branch and then yields no events at all, which is easy to miss, while
`RDataFrame` throws. Check the available columns with `df.GetColumnNames()` when in
doubt.

**Generic parameters have backend-dependent types.** `GPStringValues` is
`RVec<vector<string>>` in a TTree file but `RVec<RVec<string>>` in an RNTuple file, so no
single typed lambda parameter covers both. Let the interpreter deduce the type instead:

```cpp
auto df_weighted = df.Define("event_weight",
                             "std::stod(std::string(GPStringValues[0][0]))");
```

### Alternative: RNTuple-only `RNTupleReader`

The rest of this section describes the native RNTuple reading API. It only works on
RNTuple files, so use it only for an analysis that will never be pointed at a campaign
TTree file.

### Overview of Changes

The main differences between TTree and RNTuple APIs:

| Feature | TTree API | RNTuple API |
|---------|-----------|-------------|
| Reader | `TTreeReader` | `ROOT::Experimental::RNTupleReader` |
| Field access | `TTreeReaderArray<T>` | `RNTupleReader::GetView<T>()` |
| Tree name | Required ("events") | Not used (single dataset per file) |
| Iteration | `reader.Next()` | Range-based for loop or manual iteration |

### Header Files

Replace TTree headers with RNTuple headers:

```cpp
// Old TTree includes
#include <TChain.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

// New RNTuple includes
#include <ROOT/RNTupleReader.hxx>
```

### Opening Files

#### TTree Approach (Old)

```cpp
TChain *mychain = new TChain("events");
mychain->Add(rec_file.c_str());
TTreeReader tree_reader(mychain);
```

#### RNTuple Approach (New)

```cpp
using ROOT::RNTupleReader;

auto ntuple = RNTupleReader::Open("events", rec_file);
if (!ntuple) {
  fmt::print(stderr, "ERROR: Failed to open RNTuple from file\n");
  return 1;
}
```

**Note:** In ROOT 6.40+, RNTuple is in the `ROOT::` namespace (not `ROOT::Experimental::`). Use `ROOT::RNTupleReader` for production code.

**Note:** RNTuple does not support chaining multiple files like TChain. If you need to process multiple files, you must:
1. Process them sequentially in a loop, or
2. Use RDataFrame which can handle multiple RNTuple files

### Error Handling

**Critical:** Unlike TTree which silently continues with missing branches, RNTuple throws exceptions for missing fields. Always wrap view creation in try-catch:

```cpp
try {
  auto viewRecoNRG = ntuple->GetView<float>("ReconstructedChargedJets.energy");
  auto viewRecoMomX = ntuple->GetView<float>("ReconstructedChargedJets.momentum.x");
  // ... more views
} catch (const std::exception& e) {
  fmt::print(stderr, "ERROR: Missing required field: {}\n", e.what());
  return 1;
}
```

This ensures your analysis fails fast if required collections are missing, rather than producing incorrect results silently.

### Reading Fields

#### TTree Approach (Old)

```cpp
TTreeReaderArray<float> recoNRG = {tree_reader, "ReconstructedChargedJets.energy"};
TTreeReaderArray<float> recoMomX = {tree_reader, "ReconstructedChargedJets.momentum.x"};

// In event loop
while (tree_reader.Next()) {
    for (int i = 0; i < recoNRG.GetSize(); i++) {
        float energy = recoNRG[i];
        float px = recoMomX[i];
        // ... process data
    }
}
```

#### RNTuple Approach (New)

```cpp
auto viewRecoNRG = ntuple->GetView<float>("ReconstructedChargedJets.energy");
auto viewRecoMomX = ntuple->GetView<float>("ReconstructedChargedJets.momentum.x");

for (auto entryId : *ntuple) {
    // For vector/array fields, you get a RVec-like object
    auto energy_vec = viewRecoNRG(entryId);
    auto momx_vec = viewRecoMomX(entryId);

    for (size_t i = 0; i < energy_vec.size(); i++) {
        float energy = energy_vec.at(i);  // Use .at() for ROOT compatibility
        float px = momx_vec.at(i);
        // ... process data
    }
}
```

**Alternative: Manual entry iteration**

```cpp
for (auto i = 0; i < ntuple->GetNEntries(); ++i) {
    auto energy_vec = viewRecoNRG(i);
    // ... process
}
```

### Field Type Mapping

When getting views, use the appropriate type:

```cpp
// Integer fields
auto viewType = ntuple->GetView<int>("ReconstructedChargedJets.type");
auto viewIndex = ntuple->GetView<int>("_ReconstructedChargedJets_constituents.index");

// Float fields
auto viewEnergy = ntuple->GetView<float>("ReconstructedChargedJets.energy");
auto viewMomX = ntuple->GetView<float>("ReconstructedChargedJets.momentum.x");

// Double fields (common in MCParticles)
auto viewMCMomX = ntuple->GetView<double>("MCParticles.momentum.x");

// Unsigned int fields
auto viewBegin = ntuple->GetView<unsigned int>("ReconstructedChargedJets.constituents_begin");
auto viewEnd = ntuple->GetView<unsigned int>("ReconstructedChargedJets.constituents_end");
```

**Note on Collection Indexing:**  
The exact syntax for indexing into collections returned by `view(entryId)` may vary by ROOT version. If you encounter errors like "subscripted value is not an array", try these alternatives:
- Use `.at(i)` instead of `[i]`
- Use range-based for loops: `for (const auto& val : view(entryId))`
- Check your ROOT version's RNTuple documentation for the exact API

### Complete Migration Example

Here's a complete before/after example:

#### Before (TTree)

```cpp
#include <TChain.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

int analyze(const std::string& rec_file) {
    TChain *mychain = new TChain("events");
    mychain->Add(rec_file.c_str());
    TTreeReader tree_reader(mychain);
    
    TTreeReaderArray<float> recoNRG = {tree_reader, "ReconstructedChargedJets.energy"};
    TTreeReaderArray<float> recoMomZ = {tree_reader, "ReconstructedChargedJets.momentum.z"};
    
    while (tree_reader.Next()) {
        for (int i = 0; i < recoNRG.GetSize(); i++) {
            float energy = recoNRG[i];
            float pz = recoMomZ[i];
            // Process jet...
        }
    }
    return 0;
}
```

#### After (RNTuple)

```cpp
#include <ROOT/RNTupleReader.hxx>

int analyze(const std::string& rec_file) {
    using ROOT::RNTupleReader;  // ROOT 6.40+: use ROOT:: not ROOT::Experimental::
    
    auto ntuple = RNTupleReader::Open("events", rec_file);
    
    auto viewRecoNRG = ntuple->GetView<float>("ReconstructedChargedJets.energy");
    auto viewRecoMomZ = ntuple->GetView<float>("ReconstructedChargedJets.momentum.z");
    
    for (auto entryId : *ntuple) {
        auto energy_vec = viewRecoNRG(entryId);
        auto momz_vec = viewRecoMomZ(entryId);

        for (size_t i = 0; i < energy_vec.size(); i++) {
            float energy = energy_vec.at(i);  // Use .at() for ROOT compatibility
            float pz = momz_vec.at(i);
            // Process jet...
        }
    }
    return 0;
}
```

## Snakefile Updates

### Update Reconstruction Rule

Modify the reconstruction rule to use RNTuple output:

```python
# Before
rule my_reco_eicrecon:
    input:
        "sim_output/{DETECTOR_CONFIG}/input.edm4hep.root",
    output:
        "sim_output/{DETECTOR_CONFIG}/output.edm4eic.root",
    shell:
        """
        DETECTOR_CONFIG={wildcards.DETECTOR_CONFIG} eicrecon {input} -Ppodio:output_file={output}
        """

# After
rule my_reco_eicrecon:
    input:
        "sim_output/{DETECTOR_CONFIG}/input.edm4hep.root",
    output:
        "sim_output/{DETECTOR_CONFIG}/output.edm4eic.rnt.root",
    shell:
        """
        DETECTOR_CONFIG={wildcards.DETECTOR_CONFIG} eicrecon {input} \\
            -Ppodio:output_file={output} \\
            -Ppodio:output_backend=rntuple
        """
```

### Update File References

Update all file references throughout the Snakefile:

```python
# Before
data="sim_output/{DETECTOR_CONFIG}/pythia8NCDIS_10x100.edm4eic.root",

# After
data="sim_output/{DETECTOR_CONFIG}/pythia8NCDIS_10x100.edm4eic.rnt.root",
```

## Common Migration Patterns

### Pattern 1: Simple Field Access

```cpp
// Old
TTreeReaderArray<float> field = {tree_reader, "Collection.field"};
while (tree_reader.Next()) {
    float value = field[index];
}

// New
auto viewField = ntuple->GetView<float>("Collection.field");
for (auto entryId : *ntuple) {
    auto field_vec = viewField(entryId);
    float value = field_vec.at(index);  // Use .at() for safety and ROOT compatibility
}
```

### Pattern 2: Checking Array Size

```cpp
// Old
int size = recoNRG.GetSize();

// New
auto energy_vec = viewRecoNRG(entryId);
size_t size = energy_vec.size();
```

### Pattern 3: Conditional Field Access (Version-Dependent)

```cpp
// Old
#if EDM4EIC_BUILD_VERSION >= EDM4EIC_VERSION(8,9,0)
  TTreeReaderArray<float> recoArea = {tree_reader, "ReconstructedChargedJets.area"};
#endif

// New
#if EDM4EIC_BUILD_VERSION >= EDM4EIC_VERSION(8,9,0)
  auto viewRecoArea = ntuple->GetView<float>("ReconstructedChargedJets.area");
#endif
```

### Pattern 4: Association Tables

```cpp
// Old
TTreeReaderArray<unsigned int> recoCstsBegin = {tree_reader, "ReconstructedChargedJets.constituents_begin"};
TTreeReaderArray<unsigned int> recoCstsEnd = {tree_reader, "ReconstructedChargedJets.constituents_end"};
TTreeReaderArray<int> recoCstIndex = {tree_reader, "_ReconstructedChargedJets_constituents.index"};

while (tree_reader.Next()) {
    for (int i = 0; i < recoType.GetSize(); i++) {
        unsigned int begin = recoCstsBegin[i];
        unsigned int end = recoCstsEnd[i];
        for (unsigned int j = begin; j < end; j++) {
            int idx = recoCstIndex[j];
            // Process constituent at idx
        }
    }
}

// New
auto viewRecoCstsBegin = ntuple->GetView<unsigned int>("ReconstructedChargedJets.constituents_begin");
auto viewRecoCstsEnd = ntuple->GetView<unsigned int>("ReconstructedChargedJets.constituents_end");
auto viewRecoCstIndex = ntuple->GetView<int>("_ReconstructedChargedJets_constituents.index");

for (auto entryId : *ntuple) {
    auto cstsBegin = viewRecoCstsBegin(entryId);
    auto cstsEnd = viewRecoCstsEnd(entryId);
    auto cstIndex = viewRecoCstIndex(entryId);
    
    for (size_t i = 0; i < cstsBegin.size(); i++) {
        unsigned int begin = cstsBegin[i];
        unsigned int end = cstsEnd[i];
        for (unsigned int j = begin; j < end; j++) {
            int idx = cstIndex[j];
            // Process constituent at idx
        }
    }
}
```

## Troubleshooting

### "Cannot open RNTuple" Error

**Cause:** Trying to open a TTree file with RNTupleReader or vice versa.

**Solution:** Ensure the file was created with `-Ppodio:output_backend=rntuple` and verify the format:

```bash
root -l -q 'file.root' -e 'gDirectory->ls()'
```

Look for `RNTuple` instead of `TTree` in the output.

### Type Mismatch Errors

**Cause:** Using wrong type in `GetView<T>()`.

**Solution:** Check the field type in the RNTuple:

```cpp
ntuple->GetDescriptor().PrintInfo();
```

Common types:
- `int` for PDG codes, type fields
- `float` for most EDM4eic fields (energy, momentum)
- `double` for MCParticles
- `unsigned int` for indices and counts

### Performance Issues

**Cause:** Creating views inside the event loop.

**Solution:** Always create views once before the loop:

```cpp
// BAD - creates view every iteration
for (auto entryId : *ntuple) {
    auto view = ntuple->GetView<float>("field");  // DON'T DO THIS
}

// GOOD - creates view once
auto view = ntuple->GetView<float>("field");
for (auto entryId : *ntuple) {
    auto data = view(entryId);
}
```

### Missing Fields

**Cause:** Field name changed or doesn't exist in RNTuple.

**Solution:** List all available fields:

```cpp
ntuple->GetDescriptor().PrintInfo();
// or
for (const auto& field : ntuple->GetDescriptor().GetFieldRange()) {
    std::cout << field.GetFieldName() << std::endl;
}
```

### Alternative: the podio reader APIs

`podio::CreateDataFrame()` (from `<podio/DataSource.h>`) and `podio::makeReader()` (from
`<podio/Reader.h>`) both read either backend, so they are format-agnostic in the same way
plain `ROOT::RDataFrame` is — in fact more so, since `podio::DataSource` reports the same
column names *and* the same type names for both backends, while plain `RDataFrame` does
not (see the `GPStringValues` note above).

What they give you that flat columns do not:

- **Relations are resolved.** `link.getRec().getEnergy()` and `link.getSim().getPDG()`
  work directly, instead of reaching into `_<Collection>_<relation>.index`, which is a
  podio implementation detail whose layout has changed before (Associations → Links).
- **Subset collections are resolved.** For a subset collection, plain `RDataFrame` sees
  only `<Collection>_objIdx.index`; the podio readers hand back a populated collection.
  This is exactly the deprecated `InclusiveKinematicsTruth` case that
  `benchmarks/Inclusive/dis/analysis/dis_electrons.cxx` has to work around.
- **Schema evolution** is applied by podio. Reading raw columns bypasses podio entirely.

Note that `podio::DataSource` exposes **collections only**: one column per collection,
typed as e.g. `edm4eic::ReconstructedParticleCollection`. There are no dotted leaf columns
such as `ReconstructedChargedJets.energy`, and Frame parameters (`GPStringKeys`,
`GPStringValues`, event weights) are not exposed as columns at all
([AIDASoft/podio#996](https://github.com/AIDASoft/podio/pull/996) is an open PR to expose
event weight names). Plain `RDataFrame` exposes both.

```cpp
#include <podio/DataSource.h>
#include <ROOT/RDataFrame.hxx>
#include <edm4eic/MCRecoParticleAssociationCollection.h>

auto df = podio::CreateDataFrame(rec_file);  // TTree or RNTuple, detected automatically

df.Foreach(
    [&](const edm4eic::MCRecoParticleAssociationCollection& links) {
      for (const auto& link : links) {
        h->Fill(link.getRec().getEnergy(), link.getSim().getPDG());
      }
    },
    {"ReconstructedChargedParticleAssociations"});  // the collection, not a leaf
```

#### Limitations of `podio::DataSource` (measured with podio 1.9.0, ROOT 6.40.02)

We now use podio 1.10. These measurements have not been repeated there, but 1.10 contains
neither of the upstream fixes referenced below.

- ⚠️ **No multi-threading.** Under `ROOT::EnableImplicitMT()` the event loop hangs:
  with 4 threads it did not return on either backend (the RNTuple run was killed after
  240 s, for a file that takes 2 s single-threaded), and with 2 threads, tried on TTree
  only, it had not returned after 100 s. `podio::DataSource::SetNSlots()` never calls
  `RDataSource::SetNSlots()`, so from ROOT 6.36 on the base class slot count stays 0 and
  threads block (or crash) in `RSlotStack::GetSlot()`. Fix in flight:
  [AIDASoft/podio#1093](https://github.com/AIDASoft/podio/pull/1093).
- ⚠️ **One event loop only.** A second loop over the same `RDataFrame` silently
  yields **zero events**, with no error, and a JIT'ed action afterwards segfaults. ROOT's
  `RDataSource` contract requires consecutive loops to work. `m_rangesAvailable` was
  filled once in `SetNSlots()` and drained by `GetEntryRanges()`, so the next loop found
  it empty. Fixed upstream by
  [AIDASoft/podio#1102](https://github.com/AIDASoft/podio/pull/1102), which moved the
  assignment into `Initialize()`. Workaround until then: build a fresh DataFrame per
  loop.
- ⚠️ **Slow on RNTuple.** Reading `MCParticles.momentum.{x,y,z}` over 5000 events
  of 100 particles took 1.4–1.5 s via `CreateDataFrame` and 0.8–1.2 s via
  `makeReader`, against 0.09–0.13 s for plain `RDataFrame` on flat columns. On TTree
  all three are comparable (0.25–0.5 s).

The first two are podio bugs, not properties of the API, but neither fix has reached a
release: podio v01-10 (the latest tag) predates the merge of AIDASoft/podio#1102, and
AIDASoft/podio#1093 is still open. Re-check this section once eic-shell picks up a podio
that has them, from a newer release or as a patch. The RNTuple slowdown is separate and has
no fix in flight.

JIT compilation of string expressions (`Define`, `Filter`, `Histo1D`) *does* work with
`podio::DataSource` on RNTuple; it was not tested separately on TTree. Earlier revisions of
this guide and of `benchmarks/Jets-HF/jets/analysis/jets.cxx` claimed it did not work on
RNTuple. A likely explanation is the second-event-loop bug above, which makes a later JIT'ed
action segfault, but the original failures were not reproduced.

If you need the podio object API, prefer a plain `podio::makeReader()` frame loop over
`CreateDataFrame`: it is the fastest of the podio paths and has none of the DataSource
bugs above.

### Direct RDataFrame for RNTuple (Format-Agnostic Alternative)

When working directly with RNTuple files and needing maximum compatibility, use ROOT::RDataFrame directly on the "events" tree without going through podio::CreateDataFrame:

```cpp
#include <ROOT/RDataFrame.hxx>

int analyze(const std::string& rec_file) {
    // Works with both TTree and RNTuple by using the "events" tree name
    ROOT::RDataFrame df("events", rec_file);
    
    // All column names are directly accessible
    auto result = df.Define("Q2_el", "InclusiveKinematicsElectron.Q2")
                     .Define("x_el", "InclusiveKinematicsElectron.x")
                     .Histo1D({"h_Q2", "; Q2 (GeV^2); counts", 100, 0, 100}, "Q2_el");
    
    return 0;
}
```

**Advantages:**
- ✅ Format-agnostic: Works seamlessly with both `.root` (TTree) and `.rnt.root` (RNTuple)
- ✅ String expressions in `.Define()` work reliably with both formats
- ✅ Simpler than podio::CreateDataFrame when type definitions aren't needed
- ✅ No special includes required (just `ROOT/RDataFrame.hxx`)

**When to use:**
- When you need simple column access and calculations
- When you need guaranteed compatibility with both TTree and RNTuple formats
- When JIT compilation reliability is important
- See `benchmarks/Inclusive/dis/analysis/dis_electrons.cxx` for a complete real-world example (~800 lines using this pattern)

**Real-World Example:**

Migration of dis_electrons.cxx (DIS inclusive kinematics analysis):

```cpp
// Before: Used podio::CreateDataFrame
auto d = podio::CreateDataFrame(rec_file);
d.Define("Q2_esigma", esigma_Q2_col_name)  // No such column: DataSource exposes
                                           // collections, not dotted leaves

// After: Direct ROOT::RDataFrame (works with both formats)
ROOT::RDataFrame d("events", rec_file);
d.Define("Q2_esigma", "InclusiveKinematicsESigma.Q2")  // Works!
```

This pattern is especially useful for benchmarks that need to process both TTree (for backwards compatibility) and RNTuple (for new analyses) with identical code.

### Plain RDataFrame Alternative

If podio DataFrame is not available, you can use plain RDataFrame which also works with both TTree and RNTuple:

```cpp
// Works for both TTree and RNTuple (but less podio-aware)
ROOT::RDataFrame df("events", rec_file);

auto df_filtered = df.Filter("ReconstructedChargedJets.energy.size() > 0")
                     .Define("jet_pt", "sqrt(ReconstructedChargedJets.momentum.x[0]*ReconstructedChargedJets.momentum.x[0] + "
                                       "ReconstructedChargedJets.momentum.y[0]*ReconstructedChargedJets.momentum.y[0])");
```

This approach requires minimal code changes but may have different performance characteristics.

## Migration Considerations and Limitations

### Multiple File Processing (TChain Replacement)

**Limitation:** RNTuple does not have a direct equivalent to TChain for processing multiple files transparently.

**Solutions:**

1. **Sequential Processing** (simplest for benchmarks):
```cpp
for (const auto& filename : input_files) {
    auto ntuple = RNTupleReader::Open("events", filename);
    // Process each file
}
```

2. **RDataFrame with Multiple Files** (recommended for analysis):
```cpp
ROOT::RDataFrame df("events", {"file1.rnt.root", "file2.rnt.root", "file3.rnt.root"});
// Declarative analysis works across all files
```

3. **Format-Agnostic Wrapper** (for mixed TTree/RNTuple workflows):
Create a wrapper class that detects file format and uses TChain for TTree or sequential RNTupleReader for RNTuple.

### Backwards Compatibility Strategy

**Challenge:** Analyzing old TTree data alongside new RNTuple data requires either:
- Two versions of analysis code, or
- Format-agnostic code using RDataFrame

**Recommendations:**

1. **For Controlled Environments (Benchmarks)**:
   - Each campaign uses one format consistently
   - Cross-campaign comparisons can regenerate old data in RNTuple format if needed
   - This migration approach is suitable

2. **For General Analysis (Ongoing Studies)**:
   - Use RDataFrame which handles both formats transparently
   - Or maintain a thin abstraction layer that dispatches to TTreeReader or RNTupleReader based on file format

3. **Hybrid Approach**:
   - Store format detection logic in a utility function
   - Branch analysis code based on detected format
   - Example:
```cpp
bool isRNTuple(const std::string& filename) {
    return filename.find(".rnt.root") != std::string::npos ||
           filename.find(".rntuple.root") != std::string::npos;
}
```

### Python Support

**Status:** Both uproot (5.x) and ROOT's Python bindings (PyROOT) support RNTuple starting with ROOT 6.28+.

## Python Script Migration Patterns

Python analysis scripts can be migrated to work transparently with both TTree and RNTuple formats. The recommended approach is using **uproot 5.x**, which provides automatic format detection and a unified API for both formats.

### Overview of Python Migration Approaches

| Approach | Pros | Cons | Best For |
|----------|------|------|----------|
| **uproot 5.x** (Recommended) | ✅ Automatic format detection<br>✅ Pure Python, no ROOT install needed<br>✅ Excellent performance<br>✅ Clean, Pythonic API | ⚠️ Requires uproot >= 4.0 | Most Python analysis scripts |
| **PyROOT with podio** | ✅ Direct access to podio API<br>✅ Uses same pattern as C++ | ⚠️ Requires ROOT install<br>⚠️ Less Pythonic | Scripts that need C++ ROOT features |

### Format-Agnostic Python with uproot (Recommended)

**Key Insight:** uproot 5.x automatically handles both TTree and RNTuple formats with the same syntax. Podio creates RNTuple files with the same `events` tree/RNTuple name and branch structure as TTree files, so existing uproot code often works without modification.

#### Basic Pattern

```python
import uproot

# This works transparently with both:
# - .edm4eic.root (TTree format)
# - .edm4eic.rnt.root (RNTuple format)

# Method 1 (Recommended for RNTuple): Direct array access
file = uproot.open(rec_file)
events = file["events"]
data_Q2 = events['CollectionName.Q2'].array(library="ak")
data_x = events['CollectionName.x'].array(library="ak")

# Method 2 (Legacy, may have RNTuple issues): concatenate()
# keys = uproot.concatenate(rec_file + ':events/' + 'CollectionName')
# data_Q2 = keys['CollectionName.Q2']
# data_x = keys['CollectionName.x']
```

**Why it works:**
- uproot 5.x detects whether `events` is a TTree or RNTuple automatically
- Both formats use the same branch/field naming conventions from podio
- Direct `.array()` access is more reliable with RNTuple (avoids context manager issues)
- No code changes needed if branch names are consistent

**Note:** `concatenate()` may have compatibility issues with RNTuple RField objects. Use direct array access via `.array()` for maximum compatibility.

#### Adding Format-Agnostic Comments

To document the format-agnostic capability and help future maintainers:

```python
# Format-agnostic data loading: uproot 5.x automatically handles both TTree and RNTuple formats
# Works with:
#   - .edm4eic.root files (TTree format)
#   - .edm4eic.rnt.root files (RNTuple format)
# Both formats created by podio use the same 'events' tree/RNTuple name and branch structure

file = uproot.open(rec_file)
events = file["events"]

# Use direct array access instead of concatenate() for better RNTuple compatibility
Truth_Q2 = events['InclusiveKinematicsTruth.Q2'].array(library="ak")
Truth_x = events['InclusiveKinematicsTruth.x'].array(library="ak")
Truth = [Truth_Q2, Truth_x]
```

#### Complete Real-World Example

See `benchmarks/Inclusive/dis/analysis/kinematics_correlations.py` for a complete working example (~225 lines):

```python
#!/usr/bin/env python
import uproot as ur
import awkward as ak
import numpy as np

# No format detection needed - uproot handles it automatically
rec_file = "data.edm4eic.rnt.root"  # Works with both .edm4eic.root (TTree) and .edm4eic.rnt.root (RNTuple)

file = ur.open(rec_file)
events = file["events"]

# Load data with direct array access - works reliably with both TTree and RNTuple
Truth_Q2 = events['InclusiveKinematicsTruth.Q2'].array(library="ak")
Truth_x = events['InclusiveKinematicsTruth.x'].array(library="ak")
Truth = [Truth_Q2, Truth_x]

Electron_Q2 = events['InclusiveKinematicsElectron.Q2'].array(library="ak")
Electron_x = events['InclusiveKinematicsElectron.x'].array(library="ak")
Electron = [Electron_Q2, Electron_x]

# Process data with awkward arrays (same code for both formats)
Q2values_T = Truth[0]
Xvalues_T = Truth[1]
T_Q2s = np.array(ak.flatten(Q2values_T))
T_Xs = np.array(ak.flatten(Xvalues_T))

# Create correlation plots
import matplotlib.pyplot as plt
plt.hist2d(T_Q2s, Q2values_E, bins=20)
plt.savefig('Q2_correlation.png')
```

**Key points from this working example:**
- ✅ Opens file with `uproot.open()` then accesses the events tree
- ✅ Uses `.array(library="ak")` for direct, reliable access to both formats
- ✅ No try/except needed for format handling
- ✅ Generates correlation plots successfully for both TTree and RNTuple
- ✅ Tested with 100 events from RNTuple files

### Advanced: Explicit Format Detection (Optional)

If you need to handle formats differently or provide informative logging:

```python
import uproot

def detect_format(filename):
    """Detect if file contains TTree or RNTuple."""
    with uproot.open(filename) as file:
        # Check what 'events' is
        events = file['events']
        if 'TTree' in events.classname:
            return 'TTree'
        elif 'RNTuple' in events.classname or hasattr(events, 'file'):
            return 'RNTuple'
    return 'Unknown'

# Example usage
rec_file = "data.edm4eic.root"
format_type = detect_format(rec_file)
print(f"Detected format: {format_type}")

# Same code works regardless of format
keys = uproot.concatenate(rec_file + ':events/' + 'Collection')
```

### Alternative: PyROOT with podio.CreateDataFrame

For scripts that need ROOT features or want to mirror C++ patterns:

```python
import ROOT
from podio import CreateDataFrame

# Load file (format-agnostic, just like C++)
rec_file = "data.edm4eic.root"  # or .rnt.root
df = CreateDataFrame(rec_file)

# Use RDataFrame operations
# Define columns
df = df.Define("Q2_truth", "InclusiveKinematicsTruth.Q2")
df = df.Define("x_truth", "InclusiveKinematicsTruth.x")

# Convert to numpy for plotting
Q2_array = df.AsNumpy(["Q2_truth"])["Q2_truth"]
x_array = df.AsNumpy(["x_truth"])["x_truth"]
```

**Pros:**
- Mirrors C++ approach exactly
- Access to full ROOT ecosystem
- Type-safe column operations

**Cons:**
- Requires ROOT installation
- Less Pythonic than uproot
- Harder to use with awkward arrays

### Best Practices for Format-Agnostic Python

1. **Use uproot 5.x or later**
   ```bash
   pip install 'uproot>=5.0'
   ```

2. **Don't hardcode format assumptions**
   ```python
   # ❌ Bad - assumes TTree
   tree = file['events']
   assert isinstance(tree, uproot.TTree)
   
   # ✅ Good - works with both
   events = file['events']
   data = events.arrays(['branch1', 'branch2'])
   ```

3. **Rely on consistent naming**
   - Podio ensures both TTree and RNTuple files have the same branch/field names
   - Use the same collection and field access patterns for both formats

4. **Add format-agnostic comments**
   - Document that code works with both formats
   - List the file extensions supported
   - Note any assumptions about branch structure

5. **Test with TTree first, RNTuple later**
   - Existing TTree files are the compatibility baseline
   - RNTuple files should work with the same code
   - If RNTuple doesn't work, that's a bug in the migration (not expected with uproot 5.x)

6. **Handle legacy compatibility explicitly**
   ```python
   # Handle renamed collections gracefully
   try:
       keys = ur.concatenate(rec_file + ':events/' + 'NewCollectionName')
   except ur.KeyInFileError:
       # Fallback for older files
       keys = ur.concatenate(rec_file + ':events/' + 'OldCollectionName')
   ```

### Migration Checklist for Python Scripts

- [ ] Verify uproot version is >= 5.0 (`import uproot; print(uproot.__version__)`)
- [ ] Add format-agnostic comment at data loading section
- [ ] Test script runs without errors (syntax, imports, basic logic)
- [ ] Verify awkward array operations work (no format-specific assumptions)
- [ ] Document any collection name fallbacks for legacy compatibility
- [ ] Note in comments that script works with `.edm4eic.root` and `.edm4eic.rnt.root`

### Troubleshooting Python Migration

#### "KeyInFileError: not found in file"

**Cause:** Branch/field name doesn't exist or collection name changed.

**Solution:**
```python
# List available collections
with uproot.open(rec_file) as file:
    print(file['events'].keys())  # Works for both TTree and RNTuple
```

#### "Different array lengths" or shape mismatches

**Cause:** Usually not format-related, but rather different event content.

**Solution:** Verify the input file was created with correct simulation/reconstruction parameters.

#### Performance differences between TTree and RNTuple

**Expected:** RNTuple may be faster for columnar access, especially for large files.

**Action:** No code changes needed. Document observed performance if significant.

### Summary

**For most Python analysis scripts:**
1. Ensure uproot >= 5.0 is installed
2. Add a comment documenting format-agnostic capability
3. Existing code using `uproot.concatenate(file + ':events/' + 'Collection')` should work unchanged
4. Test with existing TTree files to verify no regressions

**The key insight:** uproot 5.x + podio's consistent naming makes most Python migrations trivial - often just adding documentation rather than changing code.

For a complete working example, see the migration of `benchmarks/Inclusive/dis/analysis/kinematics_correlations.py`.

**Usage:**
```python
import ROOT

# Open RNTuple file
ntuple = ROOT.RNTupleReader.Open("events", "output.rnt.root")

# Access data
for entry in ntuple:
    energy_view = ntuple.GetView[float]("ReconstructedChargedJets.energy")
    # Process data
```

**Note:** Python analysis may have different ergonomics than C++. For production Python analysis, consider:
- Using RDataFrame Python interface for declarative analysis
- uproot library (check RNTuple support status in your uproot version)

## References

- [ROOT RNTuple Documentation](https://root.cern/doc/master/md_tree_ntuple_v7_doc_README.html)
- [RNTuple Tutorial](https://root.cern/doc/master/ntpl001__staff_8C.html)
- [EDM4eic Documentation](https://github.com/eic/EDM4eic)
- [Podio Documentation](https://github.com/AIDASoft/podio)

## Getting Help

If you encounter issues during migration:
1. Check this guide's troubleshooting section
2. Verify ROOT version supports RNTuple (>= 6.28)
3. Confirm podio backend is compiled with RNTuple support
4. Ask in the EIC Software Group Slack channel
5. Open an issue in the physics_benchmarks repository

## Migration Checklist

When migrating a benchmark:

- [ ] Update eicrecon command with `-Ppodio:output_backend=rntuple`
- [ ] Update file extensions to `.edm4eic.rnt.root`
- [ ] Replace `TChain`/`TTreeReader` includes with `RNTupleReader`
- [ ] Convert file opening to `RNTupleReader::Open()` with null check
- [ ] Add try-catch around all `GetView<T>()` calls for error handling
- [ ] Replace all `TTreeReaderArray` with `GetView<T>()`
- [ ] Update event loop from `while (reader.Next())` to `for (auto entryId : *ntuple)`
- [ ] Update array access from `field[i]` to `view(entryId).at(i)`
- [ ] Move view creation outside event loop for performance
- [ ] Test compilation
- [ ] Verify output produces expected results
- [ ] Update documentation/comments mentioning TTree
