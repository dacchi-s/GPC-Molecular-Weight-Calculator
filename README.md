# GPC Molecular Weight Calculator

This tool calculates molecular weight from retention time using GPC (Gel Permeation Chromatography) data. It creates a calibration curve from standard substances and estimates molecular weight for unknown samples.

## What is GPC?

GPC is a method to separate molecules by size. Large molecules come out first (shorter retention time), and small molecules come out later (longer retention time). By measuring retention times of standards with known molecular weights, we can create a calibration curve to estimate unknown molecular weights.

## Features

- **Separate data files** - Standard and sample data are stored in separate files
- **Automatic peak detection** - Finds retention time from chromatogram data
- **Peak interpolation** - Uses quadratic fitting for better accuracy
- **Automatic sample calculation** - Calculates molecular weight for all samples automatically
- **Interactive calculator** - GUI tool to calculate molecular weight from any retention time
- **Calibration plot** - Visual graph showing standards and samples

## Installation

### Option 1: Using pip

Install required Python packages:

```bash
pip install pandas scikit-learn numpy matplotlib
```

### Option 2: Using conda (Recommended)

#### Method A: Using environment.yml

Create a new conda environment from the environment file:

```bash
# Create environment from environment.yml
conda env create -f environment.yml

# Activate the environment
conda activate gpc-calculator
```

#### Method B: Manual setup

Create a new conda environment and install packages:

```bash
# Create a new environment with Python 3.10
conda create -n gpc-calculator python=3.10

# Activate the environment
conda activate gpc-calculator

# Install required packages
conda install -c conda-forge pandas numpy scikit-learn matplotlib
```

#### Export environment (optional)

If you want to share your environment with others:

```bash
conda env export > environment.yml
```

#### Deactivate environment

When you are done:

```bash
conda deactivate
```

## Quick Start

```bash
# With sample data (calculate molecular weight for samples)
python Calculation-molecular-weight-from-retention-time-GPC.py standard_data.csv standard_info.csv sample_data.csv

# Without sample data (calibration curve only)
python Calculation-molecular-weight-from-retention-time-GPC.py standard_data.csv standard_info.csv
```

### Example

```bash
python Calculation-molecular-weight-from-retention-time-GPC.py examples/standard_data.csv examples/standard_info.csv examples/sample_data.csv
```

## Command-line Options

| Option | Description |
|--------|-------------|
| `standard_data` | CSV file with standard substance chromatogram data (required) |
| `standard_info` | CSV file with standard substance information (required) |
| `sample_data` | CSV file with sample chromatogram data (optional) |
| `--no-plot` | Skip the calibration curve plot (for headless environments) |
| `--no-gui` | Skip the interactive calculator tool |
| `--no-interpolation` | Use simple max value method instead of quadratic interpolation |

## Input Files

### 1. Standard Data (`standard_data.csv`)

CSV file containing chromatogram data for standard substances only.

**Format:** `examples/standard_data.csv`
```csv
Time,Glc,DEX T10,DEX T40,DEX T70
0.00,0.000,0.000,0.000,0.000
21.60,5.000,0.000,0.000,0.000
21.64,25.000,0.000,0.000,0.000
21.68,5.000,0.000,0.000,0.000
...
```

- First column: Time (minutes)
- Other columns: Signal intensity for each standard substance
- Each column name must match the standard name in `standard_info.csv`

### 2. Standard Info (`standard_info.csv`)

CSV file containing information about standard substances.

**Format:** `examples/standard_info.csv`
```csv
Name,Molecular Weight,Retention Time
Glc,180,
DEX T10,10000,
DEX T40,40000,13.89
DEX T70,70000,
```

- `Name`: Standard substance name (must match column name in `standard_data.csv`)
- `Molecular Weight`: Known molecular weight of the standard
- `Retention Time`: Optional. If empty, it will be calculated from `standard_data.csv`

**Note:** If `Retention Time` is left empty, the tool finds the peak maximum in the data column and calculates the retention time automatically.

### 3. Sample Data (`sample_data.csv`) - Optional

CSV file containing chromatogram data for samples (unknown molecular weight).

**Format:** `examples/sample_data.csv`
```csv
Time,Sample_A,Sample_B,Sample_C
0.00,0.000,0.000,0.000
15.30,8.000,0.000,0.000
15.35,15.000,5.000,2.000
15.40,8.000,8.000,5.000
...
```

- First column: Time (minutes)
- Other columns: Signal intensity for each sample
- All columns (except Time) are treated as samples

## Peak Detection Methods

### 1. Quadratic Interpolation (Default)

This method fits a quadratic curve using the peak point and its neighbors. It provides more accurate results, especially when the sampling rate is low.

```
Peak position is found by fitting: y = ax² + bx + c
Vertex (maximum) is at: x = -b / (2a)
```

### 2. Simple Max Value (`--no-interpolation`)

This method simply uses the index of the maximum value. Faster but less accurate.

```
Retention Time = index_of_max_value × 0.01
```

## Output

### 1. Console Output

```
=== Standard Substances ===
Glc: MW=180, RT=21.64 min
DEX T10: MW=10000, RT=15.32 min
DEX T40: MW=40000, RT=13.89 min
DEX T70: MW=70000, RT=13.45 min

=== Calibration Curve ===
Equation: y = -12345.67x + 289012.34
R² = 0.9987

=== Sample Results ===
Sample               Retention Time (min)  Molecular Weight
------------------------------------------------------------
Sample_A             21.64                 180.00
Sample_B             15.32                 10000.00
Sample_C             13.89                 40000.00
```

### 2. Calibration Plot

A graph showing:
- **Blue dots**: Standard substance data points
- **Red line**: Linear regression (calibration curve)
- **Green squares**: Sample results (if sample data provided)
- **Orange box**: Regression equation
- **Blue box**: R² value (goodness of fit)

### 3. Interactive Calculator

A dialog box where you can:
- Enter any retention time
- Get the estimated molecular weight
- Continue entering more values or exit

## Error Messages

The tool provides clear error messages for common problems:

| Error | Cause | Solution |
|-------|-------|----------|
| `File not found` | Wrong file path | Check the file path |
| `Missing required columns` | CSV format is wrong | Ensure `Name` and `Molecular Weight` columns exist |
| `Column not found in data file` | Standard name doesn't match data column | Make sure names match exactly |
| `At least 2 standards required` | Not enough data points | Provide at least 2 standard substances |
| `Negative retention time` | Invalid value in CSV | Check for negative values |

## Examples Directory

The `examples/` folder contains sample files:

- `standard_data.csv` - Standard substance chromatogram data
- `standard_info.csv` - Standard substance information (MW, optional RT)
- `sample_data.csv` - Sample chromatogram data for molecular weight calculation

## How It Works

1. **Load standard data** - Read chromatogram data for standard substances
2. **Load standard info** - Read molecular weight and optional retention time
3. **Find peaks** - Detect retention time for each standard (if not provided)
4. **Build calibration curve** - Perform linear regression
5. **Load sample data** (optional) - Read chromatogram data for samples
6. **Calculate samples** - Find retention time and estimate molecular weight for each sample
7. **Display results** - Show calibration equation and sample results
8. **Interactive mode** - Allow calculation for any retention time

## Tips

- Keep standard and sample data in separate files for better organization
- Use the same time axis for both standard and sample data files
- If you have pre-measured retention times, you can include them in `standard_info.csv`
- The quadratic interpolation method is recommended for better accuracy
- Use `--no-plot` and `--no-gui` for automated processing on servers

## License

MIT license.
