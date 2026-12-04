# COSMOtherm calculations

Computes the benchmark properties of the paper (Sections 2.2 and 2.3) with the CE or the LEC
of one conformer generation method:

| systype       | property                                             | COSMOtherm command                     |
|---------------|------------------------------------------------------|----------------------------------------|
| `dGsolvation` | Gibbs free energy of solvation of the solute         | `henry xh={...} tk=T GSOLV`            |
| `logK`        | log10 of the partition coefficient of the solute     | `LogP xl1={...} xl2={...} tc=t [vq=]`  |
| `LLE_NIST`    | partition coefficients (mole fractions) of all components | `Gamma xg={...} tk=T`, both phases |

```bash
python run_cosmotherm.py data/FreeSolv cosmo_files/CRENSO results/FreeSolv_CRENSO_CE --mode CE \
    --cosmotherm $COSMOTHERM/BIN-LINUX/cosmotherm \
    --ctd $COSMOTHERM/CTDATA-FILES/BP_TZVPD_FINE_25.ctd --license $COSMOLOGIC/licensefiles \
    --vq volume_quotients.json --workers 8
```

## Input

- **Systems**: one JSON file per system, as in the data set folders on Zenodo
  (`systype`, `cmpDBkeys` with the solute first, `T` in K, compositions as mole fractions and the
  experimental value).
- **COSMO files**: one folder per molecule, `<key>_<name>` (e.g. `C2H6O_001_ethanol`, water is
  `H2O`), with `COSMO_TZVPD_FINE/*.cosmo` and `energy_TZVPD_FINE/*.energy`, as written by
  COSMOconf (see ../refinement). Tautomers of a molecule are in folders
  `<key>_<name>_tautomer_<n>`. The COSMO files are not distributed, because they come from
  licensed software; ../refinement describes how to compute them.
- **Volume quotients** (`volume_quotients.json`): the measured molar volume ratio of the two
  phases of a log K solvent pair. Systems without one get the COSMOtherm estimate.

## CE and LEC

- **CE**: all conformers of the molecule and of its tautomers enter COSMOtherm as one compound,
  without weight factors; COSMOtherm weights them by their free energies in each phase.
- **LEC**: only the conformer with the lowest COSMO energy (`Total energy` in the .cosmo file)
  of the molecule itself, without tautomers.

Each conformer gets the gas-phase energy of its `.energy` file. For LLE, the partition
coefficient of component i on the mole-fraction scale is computed as
K_i = gamma_i(phase 2) / gamma_i(phase 1) at the measured phase compositions and compared with
the measured x_i(phase 1) / x_i(phase 2) (paper Section 2.3).

## Output

`OUTPUT/results.json`, one record per system with the calculated and the experimental values
(kcal/mol for dGsolvation, log units for logK, K_i for LLE), and `OUTPUT/work/` with the
COSMOtherm inputs and outputs.

## Requirements

Python 3 (standard library only) and COSMOtherm (licensed; we used COSMOtherm 2025 with
`BP_TZVPD_FINE_25.ctd`).
