# Null-Split-Frames
# Frenet and G2-frames along null curves in R^7_4

MATLAB implementation of the algorithms in the paper

> M. Akbıyık, J. Alo, S. Yamaç Akbıyık, "Null Spatial Split Octonionic Curves", Mathematics (MDPI), accepted, 2026.

The code computes

- the Frenet frame and its curvature functions along a null curve in R^7_4 (**Algorithm 1**), and
- the G2-frame and its derivative formulas along a null curve in R^7_4 (**Algorithm 2**).

Both algorithms are applied to the curve in **Example 1** of the paper.

## Requirements

- MATLAB R2023b or later
- Symbolic Math Toolbox

No other toolbox or installation is needed.

## Files

| File | Description |
|------|-------------|
| `NullFrenetframe74.m` | Algorithm 1. Main function; the local function `h` (inner product) is defined at the end of the file. |
| `NullG2frame74.m` | Algorithm 2. Main function; the local functions `h` (inner product) and `vectorproduct` (vector product in R^7_4) are defined at the end of the file. |
| `main.m` | Runs both algorithms on the curve of Example 1 and prints all values reported in Section 8. |
| `README.md` | This file. |

The local functions `h` and `vectorproduct` are adapted from [5] (see the paper's reference list). Because they are local functions, they can only be called from inside their file; copy them into a separate file if you want to use them elsewhere.

## Usage
To reproduce all results of Section 7 using the algorithms of Section 7, open MATLAB in this folder and run

```matlab
main

clc;
clear all;
syms t
assume(t,'real')

r = [ ...
    sin(t), ...
    cos(t), ...
    sin(4*t), ...
    sqrt(13)*t, ...
    sin(2*t), ...
    cos(2*t), ...
    cos(4*t)]
V = [ cos(t), ...
     -sin(t), ...
      cos(4*t), ...
      1/sqrt(13), ...
      0, ...
      0, ...
      -sin(4*t)]
[F,dFedt, DF, Eps] = NullFrenetframe74(r,V, 0);
[G,dGdt, D, Eps] = NullG2frame74(r,V, 0)
```

To apply the algorithms to your own curve:

```matlab
% Computes the Null Frenet frame and its derivative 
% for a given null split-octonion curve
%
% INPUTS:
%   r : a split octonionic curve r(t) 
%   Example r = [r1(t), r2(t), ..., r7(t)];
%   t_val  : evaluation point for numerical results (e.g., 0)
%   V = [v1(t), v2(t), ..., v7(t)]
% OUTPUTS:
%   F      : 7x7 Null Frenet frame matrix at t_val
%            [xi(t), n(t), w1(t),w2(t),w3(t),w4(t),w5(t)]
%   dFedt   : derivative matrix dFeds at t_val
%            d/dt[xi(t), n(t), eps1*w1(t),eps2*w2(t),eps3*w3(t),eps4*w4(t),eps5*w5(t)]
%   DF      :  DF matrix at t_val
%   Eps       [eps1,eps2,eps3,eps4,eps5]


% Computes the Null G2 frame and its derivative 
% for a given null split-octonion curve
%
% INPUTS:
%   r : a unit split octonionic curve r(t) 
%   Example r = [r1(t), r2(t), ..., r7(t)];
%   t_val  : evaluation point for numerical results (e.g., 0)
%   V = [v1(t), v2(t), ..., v7(t)]
% OUTPUTS:
%   G      : 7x7 Null Frenet frame matrix at t_val
%            [xi(t), n(t), w1(t),w2(t),w3(t),w4(t),w5(t)]
%   dGdt   : derivative matrix dGds at t_val
%            d/dt[xi(t), n(t), w1(t),w2(t),w3(t),w4(t),w5(t)]
%   D      :  D matrix at t_val
%   Eps       [eps1,eps2,eps3,eps4,eps5]

%[F,dFedt, D, Eps] = NullFrenetframe74(r, V, t_val);   % Algorithm 1
%[G, dGdt, D, Eps]    = NullG2frame74(r, V, t_val);       % Algorithm 2
```

The input curve must be a null curve in R^7_4. See the comments at the top of each file for the full description of inputs and outputs.

## Correspondence with the paper

| Paper | Code |
|-------|------|
| Algorithm 1 | `NullFrenetframe74.m` |
| Algorithm 2 | `NullG2frame74.m` |
| Example 1, Section 8 | `main.m` |

The comments in each file give the algorithm step and the equation number of the paper next to the corresponding lines.

## How to cite

## Citation


If you use this code, please cite both the paper and the archived code:

> M. Akbıyık, J. Alo, S. Yamaç Akbıyık, "Null Spatial Split Octonionic Curves", Mathematics (MDPI), accepted, 2026.
>
> M. Akbıyık, J. Alo, S. Yamaç Akbıyık, Null-Split-Frames (v1.0.0), Zenodo, 2026. https://doi.org/10.5281/zenodo.25286560

## License

This code is released under the MIT License.

## Contact

Mücahit Akbıyık,  Istanbul Beykent University
mucahitakbiyik@beykent.edu.tr or makbiyik@outlook.com
