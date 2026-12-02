import warnings

# Some numpy builds on macOS (Accelerate) raise spurious RuntimeWarnings in matmul
# for ordinary finite matrices (divide by zero / invalid value / overflow).
warnings.filterwarnings("ignore", message=".*encountered in matmul", category=RuntimeWarning)
