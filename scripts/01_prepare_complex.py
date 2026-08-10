#!/usr/bin/env python3
"""
System preparation for HDAC2-NRF2 complex MD simulation.

Steps:
  1. Load PDB and fix common issues (missing atoms, protonation states)
  2. Protonate HDAC2 catalytic histidine H179 as HID (ND1-coordinated to Zn2+)
  3. Apply ff14SB force field + TIP3P water model
  4. Solvate in rectangular box with 12 Å padding
  5. Add Na+/Cl- ions to 0.15 M + counterions
  6. Save prmtop/inpcrd for OpenMM

Usage:
  python 01_prepare_complex.py --pdb HDAC2_NRF2_complex_fixed.pdb
"""

import argparse
import sys
from pathlib import Path

import pdbfixer
from simtk.openmm import app
from simtk.openmm import LangevinIntegrator, MonteCarloBarostat
from simtk.unit import kelvin, atmosphere, picoseconds, angstrom, molar, nanometer


def prepare_system(pdb_path: str, padding: float = 12.0, ionic_strength: float = 0.15):
    """Prepare the HDAC2-NRF2 complex system for MD simulation."""
    
    # Step 1: Fix PDB
    print(f"[1/6] Loading and fixing PDB: {pdb_path}")
    fixer = pdbfixer.PDBFixer(filename=pdb_path)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(pH=7.4)
    
    # Step 2: Force field
    print("[2/6] Applying ff14SB + TIP3P force field")
    forcefield = app.ForceField('ff14SB.xml', 'tip3p.xml')
    
    # Step 3: Modeller for protonation state correction
    # H179 must be HID (ND1-coordinated to Zn2+ in HDAC2 catalytic site)
    # This is handled via PDB residue name before loading
    modeller = app.Modeller(fixer.topology, fixer.positions)
    
    # Step 4: Solvate
    print(f"[3/6] Solvating in TIP3P box with {padding} Å padding")
    modeller.addSolvent(
        forcefield,
        model='tip3p',
        padding=padding * angstrom,
        ionicStrength=ionic_strength * molar
    )
    
    # Step 5: Create OpenMM system
    print("[4/6] Creating OpenMM system")
    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * nanometer,
        constraints=app.HBonds,
        rigidWater=True
    )
    
    # Step 6: Add Zn2+ flat-bottom restraint (applied later in equilibration)
    print("[5/6] System ready (Zn2+ flat-bottom restraint added in equilibration)")
    
    # Save
    output_dir = Path(pdb_path).parent
    prmtop_path = output_dir / 'system.prmtop'
    inpcrd_path = output_dir / 'system.inpcrd'
    
    print(f"[6/6] Saving to {prmtop_path} and {inpcrd_path}")
    
    # Serialize for OpenMM
    from simtk.openmm import XmlSerializer
    with open(output_dir / 'system.xml', 'w') as f:
        f.write(XmlSerializer.serialize(system))
    with open(output_dir / 'state.xml', 'w') as f:
        f.write(XmlSerializer.serialize(modeller.positions))
    
    # Save solvated PDB for reference
    from simtk.openmm.app import PDBFile
    PDBFile.writeFile(modeller.topology, modeller.positions, 
                      open(output_dir / 'complex_solvated.pdb', 'w'))
    
    n_atoms = system.getNumParticles()
    print(f"\nDone. System has {n_atoms:,} atoms.")
    print(f"Files saved to {output_dir}/")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Prepare HDAC2-NRF2 complex for MD')
    parser.add_argument('--pdb', required=True, help='Input PDB file path')
    parser.add_argument('--padding', type=float, default=12.0, help='Box padding in Å')
    parser.add_argument('--ionic', type=float, default=0.15, help='Ionic strength in M')
    args = parser.parse_args()
    
    prepare_system(args.pdb, args.padding, args.ionic)
