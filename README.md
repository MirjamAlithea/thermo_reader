# MS2 Spectra Extractor

This tool extracts MS2 spectra from Thermo `.raw` files for specific peptides identified in Percolator output. It uses `ThermoRawFileParser` to retrieve the spectra data in PROXI JSON format.

## Prerequisites

1.  **Python 3.8+**
2.  **ThermoRawFileParser**:
    *   Download the **macOS / OSX** release (e.g., `ThermoRawFileParser-x.x.x-osx-x64.zip`) from the [Releases Page](https://github.com/compomics/ThermoRawFileParser/releases).
    *   Unzip it to a known location (e.g., `/Users/YourName/Documents/ThermoRawFileParser`).
    *   **Important for macOS**: You may need to remove the quarantine attribute to allow it to run:
        ```bash
        xattr -r -d com.apple.quarantine /path/to/ThermoRawFileParser-folder/
        ```

## Installation

1.  Create and activate a virtual environment:
    ```bash
    python3 -m venv .venv
    source .venv/bin/activate
    ```

2.  Install dependencies:
    ```bash
    pip install -r requirements.txt
    ```

## Usage

Run the script using the python from your virtual environment:

```bash
python extract_ms2_from_raw.py \
  --raw <path_to_raw_file> \
  --percolator <path_to_psm_file> \
  --peptide <peptide_sequence> \
  --out <output_json_path> \
  --trfp-cmd <path_to_ThermoRawFileParser_executable>
```

### Arguments

*   `--raw`: Path to the Thermo `.raw` file.
*   `--percolator`: Path to the Percolator PSM output file (CSV/TSV).
*   `--peptide`: The target peptide sequence to extract (e.g., `PEPTIDE`). Flanking residues (e.g., `K.PEPTIDE.R`) and modifications (e.g., `M[15.99]`) are automatically normalized.
*   `--out`: Path where the output JSON file will be saved.
*   `--trfp-cmd`: Path to the `ThermoRawFileParser` executable.
    *   If using the self-contained macOS app: `/path/to/ThermoRawFileParser`
    *   If using .NET/Mono: `dotnet /path/to/ThermoRawFileParser.dll`

### Example

```bash
source .venv/bin/activate

python extract_ms2_from_raw.py \
  --raw Thermo_reader/20170923_QEh1_LC1_JM_SA_HLAIp_ISHOP07A_1_R1.raw \
  --percolator Thermo_reader/20170923_QEh1_LC1_JM_SA_HLAIp_ISHOP07A_1_R1.percolator.target.pep_qValueFiltered_MQIntRt.txt \
  --peptide RYYGGGSEGGRAPK \
  --out out/RYYGGGSEGGRAPK.json \
  --trfp-cmd "/Users/MirjamAlithea/Documents/ThermoRawFileParser-v.2.0.0-dev-osx/ThermoRawFileParser"
```

## Output

The output is a JSON file containing:
*   `raw_file`: Path to the input raw file.
*   `peptide_query`: The requested peptide sequence.
*   `scan_numbers`: List of scan numbers found for the peptide.
*   `psms`: The corresponding PSM entries from the Percolator file.
*   `spectra_proxi`: The MS2 spectra data in PROXI format (m/z and intensity arrays).
