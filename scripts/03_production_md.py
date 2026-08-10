#!/usr/bin/env python3
"""
Production MD: 200 ns conventional MD for HDAC2-NRF2 complex.

NPT conditions: 300 K, 1 atm, 2 fs timestep, SHAKE on H bonds.
PME electrostatics with 10 Å real-space cutoff.
Langevin thermostat (γ=1.0 ps⁻¹), Monte Carlo barostat.
Save frames every 1 ps.

Usage:
  python 03_production_md.py --state equilibrated_state.xml --length 200
"""

import argparse
import numpy as np
from pathlib import Path
from simtk.openmm import app, LangevinIntegrator, MonteCarloBarostat
from simtk.openmm import XmlSerializer
from simtk.unit import kelvin, atmosphere, picoseconds, nanometer


def run_production(state_path, pdb_path, length_ns, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Load system
    pdb = app.PDBFile(str(pdb_path))
    
    # Build system from scratch (must match equilibration)
    forcefield = app.ForceField('ff14SB.xml', 'tip3p.xml')
    system = forcefield.createSystem(
        pdb.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0*nanometer,
        constraints=app.HBonds,
        rigidWater=True
    )
    system.addForce(MonteCarloBarostat(1*atmosphere, 300*kelvin))
    
    # Zn²⁺ flat-bottom restraint (same as Phase 3)
    from simtk.openmm import CustomBondForce
    zn_idx = None
    for atom in pdb.topology.atoms():
        if atom.residue.name in ('ZN', 'Zn'):
            zn_idx = atom.index
            break
    
    ZN_COORD = [
        ("265", "OD2", 1.886), ("177", "OD1", 1.823),
        ("179", "ND1", 2.218), ("177", "OD2", 1.823),
        ("265", "OD1", 1.886),
    ]
    
    force = CustomBondForce("0.5 * K_zn * max(0, r - r0 - tol)^2")
    force.addPerBondParameter("K_zn")
    force.addPerBondParameter("r0")
    force.addPerBondParameter("tol")
    force.setForceGroup(31)
    
    for resid, aname, ref_dist in ZN_COORD:
        for atom in pdb.topology.atoms():
            if str(atom.residue.id) == resid and atom.name == aname:
                params = [10.0, ref_dist * 0.1, 0.03]  # nm
                force.addBond(zn_idx, atom.index, params)
    system.addForce(force)
    
    # Integrator
    integrator = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
    
    # Simulation
    simulation = app.Simulation(pdb.topology, system, integrator)
    
    # Load equilibrated state
    with open(state_path) as f:
        state = XmlSerializer.deserialize(f.read())
    simulation.context.setState(state)
    
    # Reporters
    simulation.reporters.append(app.DCDReporter(
        str(output_dir / 'production.dcd'), 500))  # every 1 ps (500 steps @ 2fs)
    simulation.reporters.append(app.StateDataReporter(
        str(output_dir / 'production.log'), 5000,
        step=True, time=True, potentialEnergy=True, temperature=True,
        volume=True, density=True, separator='\t'))
    
    n_steps = int(length_ns * 500000)  # 500k steps per ns @ 2fs
    
    print(f"Starting production MD: {length_ns} ns ({n_steps:,} steps)")
    print(f"  Output: {output_dir}")
    print(f"  Frames every 1 ps, log every 10 ps")
    
    simulation.step(n_steps)
    
    # Save final state
    final_state = simulation.context.getState(getPositions=True, getVelocities=True)
    with open(output_dir / 'final_state.xml', 'w') as f:
        f.write(XmlSerializer.serialize(final_state))
    
    print(f"✓ Production MD complete. {n_steps:,} steps finished.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--state', required=True, help='Equilibrated state XML')
    parser.add_argument('--pdb', required=True, help='Solvated PDB file')
    parser.add_argument('--length', type=float, default=200, help='Length in ns')
    parser.add_argument('--output-dir', default='md_output')
    args = parser.parse_args()
    run_production(args.state, args.pdb, args.length, args.output_dir)
