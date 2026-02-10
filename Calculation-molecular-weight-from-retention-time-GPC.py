#!/usr/bin/env python3
"""
GPC Molecular Weight Calculator

This tool calculates molecular weight from retention time using GPC data.
It reads standard substance data and sample data from separate CSV files,
creates a calibration curve, and estimates molecular weight for samples.

Usage:
    python Calculation-molecular-weight-from-retention-time-GPC.py <standard_data> <standard_info> [<sample_data>]

Example:
    # With sample data
    python Calculation-molecular-weight-from-retention-time-GPC.py standard_data.csv standard_info.csv sample_data.csv

    # Without sample data (calibration curve only)
    python Calculation-molecular-weight-from-retention-time-GPC.py standard_data.csv standard_info.csv
"""

import argparse
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, List, Tuple

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score

# GUI imports (optional)
try:
    import matplotlib.pyplot as plt
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False
    plt = None

try:
    import tkinter as tk
    from tkinter import simpledialog, messagebox
    TKINTER_AVAILABLE = True
except ImportError:
    TKINTER_AVAILABLE = False
    tk = None
    simpledialog = None
    messagebox = None


# ============================= Constants =============================

# Time interval for retention time calculation (minutes)
# This converts data index to actual time in minutes
TIME_INTERVAL_MIN = 0.01

# Decimal places for displaying numbers
DECIMAL_PLACES_COEF = 2           # Slope coefficient
DECIMAL_PLACES_INTERCEPT = 2      # Y-intercept
DECIMAL_PLACES_R2 = 4             # R-squared value
DECIMAL_PLACES_RT = 2             # Retention time
DECIMAL_PLACES_MW = 0             # Molecular weight (integer)
DECIMAL_PLACES_MW_RESULT = 2      # Calculated molecular weight result


# ============================= Exception Classes =============================

class GPCError(Exception):
    """Base exception class for GPC application errors"""
    pass


class FileError(GPCError):
    """Exception for file-related errors"""
    pass


class DataValidationError(GPCError):
    """Exception for data validation errors"""
    pass


class CalculationError(GPCError):
    """Exception for calculation errors"""
    pass


# ============================= Data Classes =============================

@dataclass
class StandardsConfig:
    """Data class to hold standard substance information"""

    name: str
    molecular_weight: float
    retention_time: Optional[float] = None

    def __post_init__(self):
        """Validate molecular weight after initialization"""
        if self.molecular_weight <= 0:
            raise DataValidationError(f"Molecular weight must be positive for {self.name}")


@dataclass
class SampleResult:
    """Data class to hold sample calculation results"""

    name: str
    retention_time: float
    molecular_weight: float


@dataclass
class CalibrationModel:
    """Data class to hold calibration curve model"""

    model: LinearRegression = field(default_factory=LinearRegression)
    r_squared: Optional[float] = None
    equation: Optional[str] = None


# ============================= CSV Loading Functions =============================

def load_csv_file(file_path: Path, file_description: str = "CSV file") -> pd.DataFrame:
    """
    Common function to load CSV files

    Args:
        file_path: Path to the CSV file
        file_description: Description of the file (for error messages)

    Returns:
        pd.DataFrame: Loaded data

    Raises:
        FileError: If file cannot be read
    """
    try:
        df = pd.read_csv(file_path)
    except pd.errors.EmptyDataError:
        raise FileError(f"{file_description} is empty: {file_path}")
    except pd.errors.ParserError as e:
        raise FileError(f"Failed to parse {file_description.lower()}: {e}")
    except Exception as e:
        raise FileError(f"Unexpected error reading {file_description.lower()}: {e}")

    if df.empty:
        raise FileError(f"{file_description} contains no data rows")

    return df


# ============================= Command Line Arguments =============================

def parse_arguments() -> argparse.Namespace:
    """
    Parse command line arguments

    Returns:
        argparse.Namespace: Parsed arguments
    """
    parser = argparse.ArgumentParser(
        description="GPC Molecular Weight Calculator - Calculate molecular weight from retention time",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # With sample data
  python Calculation-molecular-weight-from-retention-time-GPC.py standard_data.csv standard_info.csv sample_data.csv

  # Without sample data (calibration curve only)
  python Calculation-molecular-weight-from-retention-time-GPC.py standard_data.csv standard_info.csv

Standard Info CSV format:
  Name,Molecular Weight,Retention Time
  Glc,180,
  DEX T10,10000,
  DEX T40,40000,13.89

Note: If Retention Time is empty, it will be calculated from standard_data.csv.
        """
    )
    parser.add_argument(
        "standard_data",
        type=str,
        help="Path to CSV file containing standard substance chromatogram data"
    )
    parser.add_argument(
        "standard_info",
        type=str,
        help="Path to CSV file containing standard substance information (MW, optional RT)"
    )
    parser.add_argument(
        "sample_data",
        type=str,
        nargs='?',
        default=None,
        help="Path to CSV file containing sample chromatogram data (optional)"
    )
    parser.add_argument(
        "--no-plot",
        action="store_true",
        help="Skip calibration curve plot (for headless environments)"
    )
    parser.add_argument(
        "--no-gui",
        action="store_true",
        help="Do not launch the interactive calculator tool"
    )
    parser.add_argument(
        "--no-interpolation",
        action="store_true",
        help="Use simple max value method instead of quadratic peak interpolation"
    )
    return parser.parse_args()


# ============================= File Validation =============================

def validate_file_exists(file_path: str, file_description: str = "File") -> Path:
    """
    Check if a file exists

    Args:
        file_path: Path to the file
        file_description: Description of the file (for error messages)

    Returns:
        Path: Path object

    Raises:
        FileError: If file does not exist
    """
    path = Path(file_path)
    if not path.exists():
        raise FileError(f"{file_description} not found: {file_path}")
    if not path.is_file():
        raise FileError(f"{file_description} is not a file: {file_path}")
    return path


# ============================= Data Loading =============================

def _normalize_string_value(value) -> Optional[str]:
    """
    Normalize string values and properly handle NaN and empty strings

    Args:
        value: Value from pandas Series

    Returns:
        Optional[str]: Normalized string, or None if NaN
    """
    if pd.isna(value):
        return None
    str_value = str(value).strip()
    if str_value.lower() == 'nan':
        return None
    return str_value if str_value else None


def load_standards_from_info(
    file_path: Path,
    data_df: Optional[pd.DataFrame] = None,
    use_interpolation: bool = True
) -> List[StandardsConfig]:
    """
    Load standard substance information from CSV file

    Args:
        file_path: Path to the standard info CSV file
        data_df: Standard chromatogram data DataFrame (for automatic retention time calculation)
        use_interpolation: Whether to use quadratic peak interpolation

    Returns:
        List[StandardsConfig]: List of standard substance information

    Raises:
        FileError: If file cannot be read
        DataValidationError: If data format is invalid
    """
    df = load_csv_file(file_path, "Standard info file")

    # Check required columns
    required_columns = ['Name', 'Molecular Weight']
    missing_columns = [col for col in required_columns if col not in df.columns]
    if missing_columns:
        raise DataValidationError(
            f"Standard info file missing required columns: {', '.join(missing_columns)}\n"
            f"Required: {', '.join(required_columns)}\n"
            f"Found: {', '.join(df.columns)}"
        )

    # Retention Time column is optional
    has_retention_time = 'Retention Time' in df.columns

    standards = []
    for idx, row in df.iterrows():
        # Get and validate name
        name = _normalize_string_value(row.get('Name'))
        if not name:
            raise DataValidationError(f"Row {idx + 1} has empty or invalid Name")

        # Get and validate molecular weight
        try:
            molecular_weight = float(row['Molecular Weight'])
        except (ValueError, TypeError):
            raise DataValidationError(
                f"Invalid molecular weight for '{name}' at row {idx + 1}: {row['Molecular Weight']}"
            )

        # Get retention time (optional)
        retention_time = None
        if has_retention_time:
            rt_value = row.get('Retention Time', None)
            if pd.notna(rt_value):
                try:
                    retention_time = float(rt_value)
                    if retention_time < 0:
                        raise DataValidationError(
                            f"Negative retention time for '{name}' at row {idx + 1}"
                        )
                except (ValueError, TypeError) as e:
                    if isinstance(e, DataValidationError):
                        raise
                    print(f"Warning: Invalid retention time for '{name}' at row {idx + 1}, will calculate from data")

        # Calculate retention time from standard data file if empty
        if retention_time is None and data_df is not None:
            if name not in data_df.columns:
                raise DataValidationError(
                    f"Column '{name}' not found in standard data file for calculating retention time\n"
                    f"Available columns: {', '.join(data_df.columns)}"
                )
            # Calculate retention time using interpolation or simple method
            if use_interpolation:
                retention_time = calculate_retention_time_with_interpolation(data_df[name], name)
            else:
                retention_time = calculate_retention_time_simple(data_df[name], name)

        # Error if retention time is still None
        if retention_time is None:
            raise DataValidationError(
                f"Cannot determine retention time for '{name}'\n"
                "Please provide Retention Time in standard info file or ensure column exists in standard data file"
            )

        standards.append(StandardsConfig(
            name=name,
            molecular_weight=molecular_weight,
            retention_time=retention_time
        ))

    return standards


def load_standard_data(file_path: Path) -> pd.DataFrame:
    """
    Load standard chromatogram data file

    Args:
        file_path: Path to the standard data CSV file

    Returns:
        pd.DataFrame: Standard chromatogram data

    Raises:
        FileError: If file cannot be read
    """
    return load_csv_file(file_path, "Standard data file")


def load_sample_data(file_path: Path) -> pd.DataFrame:
    """
    Load sample chromatogram data file

    Args:
        file_path: Path to the sample data CSV file

    Returns:
        pd.DataFrame: Sample chromatogram data

    Raises:
        FileError: If file cannot be read
    """
    return load_csv_file(file_path, "Sample data file")


# ============================= Retention Time Calculation =============================

def calculate_retention_time_simple(series: pd.Series, name: str) -> float:
    """
    Calculate retention time from data series (simple version)

    This method uses the index of the maximum value as the retention time.

    Args:
        series: Data series
        name: Substance name (for error messages)

    Returns:
        float: Retention time in minutes

    Raises:
        CalculationError: If calculation fails
    """
    try:
        idx_max = series.idxmax()
        retention_time = float(idx_max) * TIME_INTERVAL_MIN
        return retention_time
    except Exception as e:
        raise CalculationError(f"Failed to calculate retention time for '{name}': {e}")


def calculate_retention_time_with_interpolation(series: pd.Series, name: str) -> float:
    """
    Calculate retention time from data series (interpolation version)

    This method performs quadratic curve fitting using the peak point and
    its neighbors to find a more accurate retention time.

    Args:
        series: Data series
        name: Substance name (for error messages)

    Returns:
        float: Retention time in minutes

    Raises:
        CalculationError: If calculation fails
    """
    try:
        # Get index of maximum value
        idx_max = int(series.idxmax())

        # Check data series length
        series_len = len(series)
        if series_len < 3:
            # Not enough data points, fall back to simple method
            return calculate_retention_time_simple(series, name)

        # Cannot interpolate if at the edge
        if idx_max == 0 or idx_max >= series_len - 1:
            return calculate_retention_time_simple(series, name)

        # Get peak value and its neighbors
        y_minus = float(series.iloc[idx_max - 1])
        y_peak = float(series.iloc[idx_max])
        y_plus = float(series.iloc[idx_max + 1])

        # Calculate vertex position of quadratic function
        # For y = a(x - h)² + k, the vertex is at x = h
        # We find the vertex passing through 3 points: (-1, y_minus), (0, y_peak), (1, y_plus)
        #
        # Vertex offset δ = (y_minus - y_plus) / (2 * (y_plus + y_minus - 2 * y_peak))
        #
        # Derivation:
        #   Assume quadratic function: y = ax² + bx + c
        #   Since it passes through 3 points:
        #     y_minus = a(-1)² + b(-1) + c = a - b + c
        #     y_peak  = a(0)²  + b(0)  + c = c
        #     y_plus  = a(1)²  + b(1)  + c = a + b + c
        #
        #   Therefore: a = (y_plus + y_minus - 2*y_peak) / 2
        #              b = (y_plus - y_minus) / 2
        #
        #   Vertex x-coordinate: x = -b / (2a)
        #                      = -(y_plus - y_minus)/2 / (y_plus + y_minus - 2*y_peak)
        #                      = (y_minus - y_plus) / (2 * (y_plus + y_minus - 2*y_peak))

        denominator = 2 * (y_plus + y_minus - 2 * y_peak)

        # If denominator is nearly zero (3 points are on a straight line)
        if abs(denominator) < 1e-10:
            return float(idx_max) * TIME_INTERVAL_MIN

        offset = (y_minus - y_plus) / denominator

        # Corrected index (usually in range -0.5 to 0.5)
        idx_refined = idx_max + offset

        # Validate result (fall back if result is physically impossible)
        # Exclude impossible ranges (more than ±1 index)
        if abs(offset) > 1.0:
            print(f"Warning: Interpolation result out of range for '{name}', using simple method")
            return calculate_retention_time_simple(series, name)

        # Log when interpolation improves accuracy
        if abs(offset) > 0.01:  # More than 1% correction
            rt_simple = float(idx_max) * TIME_INTERVAL_MIN
            rt_interpolated = float(idx_refined) * TIME_INTERVAL_MIN
            print(f"  {name}: Simple RT = {rt_simple:.4f} min, Interpolated RT = {rt_interpolated:.4f} min (offset: {offset:.3f})")

        return float(idx_refined) * TIME_INTERVAL_MIN

    except Exception as e:
        raise CalculationError(f"Failed to calculate retention time for '{name}': {e}")


# ============================= Calibration Curve =============================

def build_calibration_curve(standards: List[StandardsConfig]) -> CalibrationModel:
    """
    Create calibration curve (linear regression model) from standard substances

    Args:
        standards: List of standard substance information

    Returns:
        CalibrationModel: Calibration curve model

    Raises:
        DataValidationError: If not enough standard substances
        CalculationError: If calculation fails
    """
    if len(standards) < 2:
        raise DataValidationError("At least 2 standards are required for calibration curve")

    # Prepare data
    retention_times = np.array([s.retention_time for s in standards]).reshape(-1, 1)
    molecular_weights = np.array([s.molecular_weight for s in standards])

    # Create and train linear regression model
    model = LinearRegression()
    try:
        model.fit(retention_times, molecular_weights)
    except Exception as e:
        raise CalculationError(f"Failed to fit calibration curve: {e}")

    # Calculate R² value
    predictions = model.predict(retention_times)
    r_squared = r2_score(molecular_weights, predictions)

    # Create regression equation string
    equation = f"y = {model.coef_[0]:.{DECIMAL_PLACES_COEF}f}x + {model.intercept_:.{DECIMAL_PLACES_INTERCEPT}f}"

    # Display standard substance information
    print("\n=== Standard Substances ===")
    for s in standards:
        print(f"{s.name}: MW={s.molecular_weight:.{DECIMAL_PLACES_MW}f}, RT={s.retention_time:.{DECIMAL_PLACES_RT}f} min")
    print(f"\n=== Calibration Curve ===")
    print(f"Equation: {equation}")
    print(f"R² = {r_squared:.{DECIMAL_PLACES_R2}f}")

    return CalibrationModel(model=model, r_squared=r_squared, equation=equation)


# ============================= Molecular Weight Calculation =============================

def calculate_molecular_weight(model: CalibrationModel, retention_time: float) -> float:
    """
    Calculate molecular weight from retention time

    Args:
        model: Calibration curve model
        retention_time: Retention time in minutes

    Returns:
        float: Estimated molecular weight
    """
    molecular_weight = model.model.predict([[retention_time]])[0]
    return float(molecular_weight)


def calculate_samples_molecular_weight(
    sample_df: pd.DataFrame,
    calibration_model: CalibrationModel,
    use_interpolation: bool = True
) -> List[SampleResult]:
    """
    Calculate molecular weight for all samples in the data frame

    Args:
        sample_df: Sample chromatogram data DataFrame
        calibration_model: Calibration curve model
        use_interpolation: Whether to use quadratic peak interpolation

    Returns:
        List[SampleResult]: List of sample calculation results
    """
    results = []

    # Get sample columns (exclude Time column if it exists)
    if 'Time' in sample_df.columns:
        sample_columns = [col for col in sample_df.columns if col != 'Time']
    else:
        sample_columns = sample_df.columns.tolist()

    for sample_name in sample_columns:
        try:
            # Calculate retention time for this sample
            if use_interpolation:
                retention_time = calculate_retention_time_with_interpolation(
                    sample_df[sample_name], sample_name
                )
            else:
                retention_time = calculate_retention_time_simple(
                    sample_df[sample_name], sample_name
                )

            # Calculate molecular weight using calibration curve
            molecular_weight = calculate_molecular_weight(calibration_model, retention_time)

            results.append(SampleResult(
                name=sample_name,
                retention_time=retention_time,
                molecular_weight=molecular_weight
            ))

        except CalculationError as e:
            print(f"Warning: Failed to calculate for '{sample_name}': {e}")

    return results


def display_sample_results(results: List[SampleResult]) -> None:
    """
    Display sample calculation results

    Args:
        results: List of sample calculation results
    """
    if not results:
        print("\n=== Sample Results ===")
        print("No samples calculated.")
        return

    print("\n=== Sample Results ===")
    print(f"{'Sample':<20} {'Retention Time (min)':<20} {'Molecular Weight'}")
    print("-" * 60)

    for result in results:
        print(f"{result.name:<20} {result.retention_time:<20.{DECIMAL_PLACES_RT}f} {result.molecular_weight:.{DECIMAL_PLACES_MW_RESULT}f}")


# ============================= Calibration Plot =============================

def plot_calibration_curve(
    standards: List[StandardsConfig],
    calibration_model: CalibrationModel,
    sample_results: Optional[List[SampleResult]] = None
) -> None:
    """
    Plot the calibration curve

    Args:
        standards: List of standard substance information
        calibration_model: Calibration curve model
        sample_results: Optional list of sample results to plot
    """
    if not MATPLOTLIB_AVAILABLE:
        print("Warning: Matplotlib not available, skipping plot")
        return

    retention_times = np.array([s.retention_time for s in standards]).reshape(-1, 1)
    molecular_weights = np.array([s.molecular_weight for s in standards])

    predictions = calibration_model.model.predict(retention_times)

    plt.figure(figsize=(10, 6))

    # Plot standard substances
    plt.scatter(retention_times, molecular_weights, color='blue', label='Standards', zorder=3)
    plt.plot(retention_times, predictions, color='red', label='Calibration Curve', zorder=2)

    # Plot samples if provided
    if sample_results:
        sample_rt = np.array([s.retention_time for s in sample_results]).reshape(-1, 1)
        sample_mw = np.array([s.molecular_weight for s in sample_results])
        plt.scatter(sample_rt, sample_mw, color='green', marker='s', s=100,
                   label='Samples', zorder=4, alpha=0.7)

    plt.title('Molecular Weight vs. Retention Time')
    plt.xlabel('Retention Time (min)')
    plt.ylabel('Molecular Weight')
    plt.legend()
    plt.grid(True)

    # Display regression equation and R² value
    plt.figtext(
        0.15, 0.85,
        calibration_model.equation,
        fontsize=12,
        bbox={"facecolor": "orange", "alpha": 0.5, "pad": 5}
    )
    plt.figtext(
        0.15, 0.8,
        f"R² = {calibration_model.r_squared:.{DECIMAL_PLACES_R2}f}",
        fontsize=12,
        bbox={"facecolor": "lightblue", "alpha": 0.5, "pad": 5}
    )

    plt.tight_layout()
    plt.show()


# ============================= Interactive Calculator =============================

def interactive_calculator(calibration_model: CalibrationModel) -> None:
    """
    Interactive tool to calculate molecular weight from retention time using GUI

    Args:
        calibration_model: Calibration curve model
    """
    if not TKINTER_AVAILABLE:
        print("Warning: Tkinter not available, skipping interactive calculator")
        print("You can calculate molecular weight using the calibration equation manually.")
        return

    root = tk.Tk()
    root.withdraw()

    try:
        while True:
            retention_time = simpledialog.askfloat(
                "Input",
                "Enter the retention time (min):\n(Press Cancel to exit)"
            )
            if retention_time is None:
                break

            if retention_time < 0:
                messagebox.showerror("Error", "Retention time must be positive")
                continue

            molecular_weight = calculate_molecular_weight(calibration_model, retention_time)
            messagebox.showinfo(
                "Result",
                f"Retention Time: {retention_time:.{DECIMAL_PLACES_RT}f} min\n"
                f"Estimated Molecular Weight: {molecular_weight:.{DECIMAL_PLACES_MW_RESULT}}"
            )
    finally:
        root.destroy()


# ============================= Main Function =============================

def main() -> None:
    """Main processing function"""
    args = parse_arguments()

    try:
        # Validate file paths
        standard_data_path = validate_file_exists(args.standard_data, "Standard data file")
        standard_info_path = validate_file_exists(args.standard_info, "Standard info file")

        print(f"Loading standard data from: {standard_data_path}")
        print(f"Loading standard info from: {standard_info_path}")

        # Display peak detection method
        if args.no_interpolation:
            print("Peak detection method: Simple (max value)")
        else:
            print("Peak detection method: Quadratic interpolation")

        # Load standard data file
        standard_df = load_standard_data(standard_data_path)

        # Load standard info file
        use_interpolation = not args.no_interpolation
        standards = load_standards_from_info(standard_info_path, standard_df, use_interpolation)

        # Build calibration curve
        calibration_model = build_calibration_curve(standards)

        # Handle sample data if provided
        sample_results = None
        if args.sample_data:
            sample_path = validate_file_exists(args.sample_data, "Sample data file")
            print(f"Loading sample data from: {sample_path}")

            sample_df = load_sample_data(sample_path)

            # Calculate molecular weight for samples
            sample_results = calculate_samples_molecular_weight(
                sample_df, calibration_model, use_interpolation
            )

            # Display sample results
            display_sample_results(sample_results)

        # Plot calibration curve
        if not args.no_plot:
            plot_calibration_curve(standards, calibration_model, sample_results)

        # Launch interactive calculator
        if not args.no_gui:
            interactive_calculator(calibration_model)

    except GPCError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Unexpected error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
