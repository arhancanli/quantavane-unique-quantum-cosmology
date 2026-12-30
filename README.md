# When does a homogeneous quantum universe have exactly one evolution?

**Arhan Canli** (Quantavane). Preprint, version 1.1, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A universe that is the same at every point has finitely many degrees of freedom. With a massless scalar field φ as its clock the quantum constraint reads

    −∂²Ψ/∂φ² = ΘΨ,   Θ = p_α² − p₊² − p₋² − U,   p = −i∂,

where α is the logarithm of the mean scale factor, β₊ and β₋ measure the anisotropy, and U contains the spatial curvature and the cosmological constant Λ. The formula alone fixes the evolution if Θ, defined on smooth functions of compact support, has **exactly one self-adjoint extension**. If there are more, something has to be added, usually a boundary condition at zero or at infinite volume. The deficiency indices count this freedom.

## The criterion
Let U be a sum of walls cᵢ exp(wᵢ) with cᵢ > 0 and linear functions wᵢ on a Minkowski space with at least one space direction.

- If no non-zero combination of the wᵢ with nonnegative coefficients is timelike or lightlike, there is exactly one self-adjoint extension. This is a special case of a theorem for general potentials.
- If some such combination is timelike, both deficiency indices are infinite.
- The borderline case is **open**, except for potentials that are invariant under translations in a lightlike direction; for these there is exactly one extension.

## Homogeneous universes with the scalar clock
Diagonal Bianchi models of class A:

| Type | Λ = 0, classical motion | Λ = 0, quantum | Λ > 0, quantum |
|---|---|---|---|
| I, II, VI₀, VII₀ | complete | exactly one extension | infinite indices |
| VIII | not complete | infinite indices | infinite indices |
| IX | complete | exactly one extension ([later paper](https://github.com/arhancanli/quantavane-quantum-mixmaster)) | infinite indices |

For type IX without cosmological constant the paper proves that the classical motion is complete, that the rotationally symmetric model (symmetry imposed before quantisation) has exactly one extension, and that square integrable solutions of Θψ = ±iψ with finite energy at one value of α lose nothing at the bang. The full model has exactly one extension as well. Version 1.0 had left this open; it is proved in [The quantum mixmaster universe has exactly one evolution with a scalar field as clock](https://github.com/arhancanli/quantavane-quantum-mixmaster), together with the result that for Λ < 0 there is exactly one extension for all six types.

**Fluid clocks.** If a perfect fluid p = wρ with w < 1 is the clock, both indices are infinite for all six types and every Λ, for ordering constants 0 ≤ ν < 3(1−w)/2; the Laplace–Beltrami ordering has ν = 3(1−w)/4. For type I with Λ = 0 this holds for every ν.

**Two further applications.** Scalar fields with exponential potentials (threshold √6), and Toda systems: exactly one extension for finite and affine type, infinite indices for indefinite type.

## What was known
- Self-adjoint extensions exist for every symmetric ordering, for type I with a fluid clock each mode has deficiency indices (1,1), and for types V and IX with a fluid clock in a certain ordering there is more than one extension: **Sridip Pal** and **Narayan Banerjee** ([arXiv:1411.1167](https://arxiv.org/abs/1411.1167), [arXiv:1601.00460](https://arxiv.org/abs/1601.00460)).
- For the flat isotropic universe with Λ > 0 and the scalar clock there is more than one extension, because the volume becomes infinite at a finite value of the clock: **Tomasz Pawłowski** and **Abhay Ashtekar** ([arXiv:1112.0360](https://arxiv.org/abs/1112.0360)).
- Singularities persist in several homogeneous models although the evolution is unitary: **Abhay Ashtekar**, **Ranjeet Tate** and **Claes Uggla** ([arXiv:gr-qc/9302027](https://arxiv.org/abs/gr-qc/9302027)).

Section 1.3 of the paper has more references and says what was searched. The search was limited, and most papers were read as abstracts only. We make no claim of priority.

## What is not shown
- Nothing is proved about the full theory of quantum gravity. The models are homogeneous, with diagonal metrics, one clock at a time and a fixed lapse, measure and ordering.
- Uniqueness of the evolution does not mean that the singularity is absent. In type I wave packets run into the bang, and the evolution is unique all the same.
- More than one extension does not make a model inconsistent. Each extension gives a unitary evolution.
- Open: the borderline case of the criterion, fluid clocks with ν ≥ 3(1−w)/2 for types II to IX.

## Program
The proofs are by hand and do not use a computer. `programs/checks.py` (Python 3.9 or newer, standard library only, about a second) checks the algebraic identities of the paper with exact rational arithmetic: the curvature polynomial, the constraint, the norms of the walls, the energy identities, the identities for type IX, and two cases with elementary solutions. It contains controls, wrong versions that it has to reject. The estimates are not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
