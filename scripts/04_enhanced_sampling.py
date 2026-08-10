#!/usr/bin/env python3
"""
Enhanced sampling pipeline: SMD → Relaxation → Umbrella Sampling → WHAM

Step 1: Steered MD — pull H179 toward K506 (k=5.0 kcal/mol/Å², 7.55→4.0 Å over 2 ns)
Step 2: Relaxation MD — 20 ns unbiased from SMD endpoint
Step 3: Umbrella Sampling — 9 windows (4–12 Å, k=10 kcal/mol/Å², 2+5 ns each)
Step 4: WHAM — reconstruct PMF with bootstrap errors

Usage:
  python 04_enhanced_sampling.py --md-final final_state.xml --pdb complex_solvated.pdb
"""

import argparse
import numpy as np
from pathlib import Path
from simtk.openmm import app, LangevinIntegrator, MonteCarloBarostat, CustomBondForce
from simtk.openmm import XmlSerializer
from simtk.unit import kelvin, atmosphere, picoseconds, nanometer


# === Atom selection for H179(NE2) — K506(NZ) distance ===
H179_NE2_RESID = "179"
H179_NE2_NAME = "NE2"
K506_NZ_RESID = "506"  
K506_NZ_NAME = "NZ"

# SMD parameters
SMD_K = 5.0       # kcal/mol/Å²
SMD_TARGET = 4.0  # Å

# Umbrella sampling parameters
US_WINDOWS = list(range(4, 13))  # 4,5,6,...,12 Å
US_K = 10.0      # kcal/mol/Å²
US_EQ = 2000     # ps equilibration per window
US_PROD = 5000   # ps production per window


def find_atom_indices(topology):
    """Find H179:NE2 and K506:NZ atom indices."""
    h179_idx = k506_idx = None
    for atom in topology.atoms():
        if str(atom.residue.id) == H179_NE2_RESID and atom.name == H179_NE2_NAME:
            h179_idx = atom.index
        if str(atom.residue.id) == K506_NZ_RESID and atom.name == K506_NZ_NAME:
            k506_idx = atom.index
    assert h179_idx is not None, f"H179:{H179_NE2_NAME} not found"
    assert k506_idx is not None, f"K506:{K506_NZ_NAME} not found"
    return h179_idx, k506_idx


def run_smd(system, topology, positions, h179_idx, k506_idx, output_dir):
    """Steered MD: pull H179 toward K506."""
    print("\n" + "=" * 60)
    print("Step 1: Steered MD")
    print(f"  Pulling H179(NE2)→K506(NZ), k={SMD_K} kcal/mol/Å²")
    print(f"  Target distance: {SMD_TARGET} Å over 2 ns")
    print("=" * 60)
    
    smd_force = CustomBondForce(
        f"0.5*K_smd*(r - r_target)^2"
    )
    smd_force.addPerBondParameter("K_smd")
    smd_force.addPerBondParameter("r_target")
    smd_force.addBond(h179_idx, k506_idx, [SMD_K * 4184, SMD_TARGET * 0.1])  # nm
    system.addForce(smd_force)
    
    integrator = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
    simulation = app.Simulation(topology, system, integrator)
    simulation.context.setPositions(positions)
    
    simulation.reporters.append(app.DCDReporter(
        str(output_dir / 'smd.dcd'), 500))
    simulation.reporters.append(app.StateDataReporter(
        str(output_dir / 'smd.log'), 5000, step=True, time=True, separator='\t'))
    
    simulation.step(1000000)  # 2 ns @ 2fs
    
    final_state = simulation.context.getState(getPositions=True)
    print("  SMD complete.")
    return final_state.getPositions()


def run_relaxation(system_no_smd, topology, smd_positions, output_dir):
    """Relaxation MD: 20 ns unbiased from SMD endpoint."""
    print("\n" + "=" * 60)
    print("Step 2: Relaxation MD (20 ns)")
    print("  No distance restraints — monitoring rebound")
    print("=" * 60)
    
    integrator = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
    simulation = app.Simulation(topology, system_no_smd, integrator)
    simulation.context.setPositions(smd_positions)
    
    simulation.reporters.append(app.DCDReporter(
        str(output_dir / 'relaxation.dcd'), 500))
    
    simulation.step(10000000)  # 20 ns @ 2fs
    
    print("  Relaxation complete.")
    return simulation.context.getState(getPositions=True).getPositions()


def run_umbrella_sampling(system_base, topology, smd_positions, 
                          h179_idx, k506_idx, output_dir):
    """Umbrella sampling: 9 windows, 4–12 Å."""
    print("\n" + "=" * 60)
    print("Step 3: Umbrella Sampling")
    print(f"  Windows: {US_WINDOWS} Å")
    print(f"  Force constant: {US_K} kcal/mol/Å²")
    print(f"  Per window: {US_EQ} ps eq + {US_PROD} ps prod")
    print("=" * 60)
    
    window_data = []
    
    for window_center in US_WINDOWS:
        print(f"\n  Window {window_center} Å ...")
        
        # Create umbrella restraint
        system = XmlSerializer.deserialize(XmlSerializer.serialize(system_base))
        umbrella = CustomBondForce("0.5*K_us*(r - r_center)^2")
        umbrella.addPerBondParameter("K_us")
        umbrella.addPerBondParameter("r_center")
        umbrella.addBond(h179_idx, k506_idx, [US_K * 4184, window_center * 0.1])  # nm
        system.addForce(umbrella)
        
        integrator = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
        simulation = app.Simulation(topology, system, integrator)
        simulation.context.setPositions(smd_positions)
        
        # Equilibration
        simulation.step(int(US_EQ / 0.002))  # convert ps to steps
        
        # Production — save distance every 1 ps
        distances = []
        n_prod_steps = int(US_PROD / 0.002)
        save_interval = 500  # every 1 ps
        
        for step in range(0, n_prod_steps, save_interval):
            simulation.step(save_interval)
            state = simulation.context.getState(getPositions=True)
            pos = state.getPositions(asNumpy=True)
            dist = np.linalg.norm(
                pos[h179_idx].value_in_unit(nanometer) - 
                pos[k506_idx].value_in_unit(nanometer)
            )
            distances.append(dist * 10)  # convert nm to Å
        
        window_data.append({
            'center': window_center,
            'distances': np.array(distances)
        })
        print(f"    {len(distances)} frames, mean={np.mean(distances):.2f} Å")
    
    # Save all window data
    np.savez(output_dir / 'umbrella_distances.npz',
             **{f'window_{w}': d['distances'] for w, d in zip(US_WINDOWS, window_data)})
    
    print("\n✓ Umbrella sampling complete.")
    return window_data


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--md-final', required=True)
    parser.add_argument('--pdb', required=True)
    parser.add_argument('--output-dir', default='enhanced_sampling')
    args = parser.parse_args()
    
    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    
    # This is a skeleton — full pipeline requires proper system building
    # matching the equilibration and production MD parameters
    print("Enhanced sampling pipeline skeleton.")
    print("Full execution requires GPU hardware and ~72 hours compute time.")
