# Composite-spectrum-mode

Repository used for running experiments in "A unified boundary integral framework for spectral analysis of operators in composite materials."
In short, it mainly computes the spectrum and associated eigenmodes of the volume operator for the analytic continuation method of two-phase composite materials via the boundary integral method.

Implementations for periodic composite materials are still ongoing, and a prototype can be seen in the periodic folder. (following Barnett et al. 2018 paper)
Additionally, it computes the electric potentials and fields for perfectly conducting inclusions.

# Dependencies

The main implementations here require ChunkIE: a MATLAB integral equation toolbox. For detailed instructions on the package, please refer to: https://github.com/fastalgorithms/chunkie.

# Usage

Make sure the helpers and geometry folder are added to the path.

