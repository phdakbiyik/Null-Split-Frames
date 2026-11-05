# Null-Split-Frames
# Frenet and G2-frames along null curves in R^7_4

MATLAB implementation of the algorithms in the paper

> M. Akbıyık, J. Alo, S. Yamaç Akbıyık, *<Paper title>*, <Journal>, <Year>. DOI: <paper DOI>

The code computes

- the Frenet frame and its curvature functions along a null curve in R^7_4 (**Algorithm 1**), and
- the G2-frame and its derivative formulas along a null curve in R^7_4 (**Algorithm 2**).

Both algorithms are applied to the curve in **Example 7.1** of the paper.

## Requirements

- MATLAB R2023b or later
- Symbolic Math Toolbox

No other toolbox or installation is needed.

## Files

| File | Description |
|------|-------------|
| `NullFrenetframe74.m` | Algorithm 1. Main function; the local function `h` (inner product) is defined at the end of the file. |
| `NullG2frame74.m` | Algorithm 2. Main function; the local functions `h` (inner product) and `vectorproduct` (vector product in R^7_4) are defined at the end of the file. |
| `main.m` | Runs both algorithms on the curve of Example 7.1 and prints all values reported in Section 7. |
| `README.md` | This file. |

The local functions `h` and `vectorproduct` are adapted from [5] (see the paper's reference list). Because they are local functions, they can only be called from inside their file; copy them into a separate file if you want to use them elsewhere.

## Usage

To reproduce all results of Section 7, open MATLAB in this folder and run

```matlab
main
```

To apply the algorithms to your own curve:

```matlab
syms t
x  = [ ... ];          % null curve in R^7_4, components x1(t), ..., x7(t)
t0 = ... ;             % evaluation point

[F, kappa] = NullFrenetframe74(x, t0);   % Algorithm 1
[G, dG]    = NullG2frame74(x, t0);       % Algorithm 2
```

The input curve must be a null curve in R^7_4. See the comments at the top of each file for the full description of inputs and outputs.

## Correspondence with the paper

| Paper | Code |
|-------|------|
| Algorithm 1 | `NullFrenetframe74.m` |
| Algorithm 2 | `NullG2frame74.m` |
| Example 7.1, Section 7 | `main.m` |

The comments in each file give the algorithm step and the equation number of the paper next to the corresponding lines.

## How to cite

If you use this code, please cite both the paper and the archived code:

> M. Akbıyık, J. Alo, S. Yamaç Akbıyık, *<Paper title>*, <Journal>, <Year>. DOI: <paper DOI>
>
> M. Akbıyık, J. Alo, S. Yamaç Akbıyık, *null-frames-R74* (v1.0.0), Zenodo, <Year>. DOI: 10.5281/zenodo.XXXXXXX

## License

This code is released under the MIT License (see `LICENSE`).

## Contact

Mücahit Akbıyık, Department of Mathematics, Istanbul Beykent University
mucahitakbiyik@beykent.edu.tr
