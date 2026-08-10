#!/usr/bin/env python3
"""
Three-phase equilibration protocol for HDAC2-NRF2 complex.

Phase 1: 100 ps NVT at 300 K (protein heavy atoms restrained, k=5 kcal/mol/Å²)
Phase 2: 1 ns NPT at 1 atm + 300 K (reduced restraints, k=1 kcal/mol/Å²)
Phase 3: 500 ps NPT with Zn²⁺ flat-bottom restraint (protein k=0.5 kcal/mol/Å²)

Usage:
  python 02_equilibrate.py --pdb complex_solvated.pdb --system system.xml
"""

import argparse
from pathlib import Path
from simtk.openmm import app, LangevinIntegrator, MonteCarloBarostat, CustomBondForce
from simtk.openmm import XmlSerializer, LocalEnergyMinimizer
from simtk.unit import kelvin, atmosphere, picoseconds, nanometer, kilojoule_per_mole, angstrom

# === Zn²⁺ flat-bottom restraint parameters ===
# Reference distances from HDAC2 crystal structures (Christianson lab)
ZN_COORD = [
    # (atom_selection_string, ref_distance_angstrom)
    ("resid 265 and name OD2", 1.886),  # ASP265:OD2
    ("resid 177 and name OD1", 1.823),  # ASP177:OD1
    ("resid 179 and name ND1", 2.218),  # HIS179:ND1
    ("resid 177 and name OD2", 1.823),  # ASP177:OD2
    ("resid 265 and name OD1", 1.886),  # ASP265:OD1
]
ZN_K = 10.0      # kcal/mol force constant
ZN_TOL = 0.3     # Å tolerance


def add_zn_flat_bottom(system, topology, positions):
    """Add flat-bottom harmonic restraint for Zn²⁺ coordination sphere.
    
    Energy = 0.5 * K * max(0, r - r0 - tol)^2
    Allows free fluctuation within tolerance; harmonic force beyond.
    """
    # Find Zn²⁺ atom index
    zn_idx = None
    for atom in topology.atoms():
        if atom.residue.name in ('ZN', 'Zn') and atom.element.symbol == 'Zn':
            zn_idx = atom.index
            break
    if zn_idx is None:
        raise ValueError("Zn²⁺ ion not found in topology")
    
    # Create custom bond force: flat-bottom on Zn-ligand distance
    force = CustomBondForce("0.5 * K_zn * max(0, r - r0 - tol)^2")
    force.addPerBondParameter("K_zn")
    force.addPerBondParameter("r0")
    force.addPerBondParameter("tol")
    force.setForceGroup(31)
    
    for atom in topology.atoms():
        for sel_str, ref_dist in ZN_COORD:
            resid = sel_str.split("resid ")[1].split(" ")[0]
            aname = sel_str.split("name ")[1].strip()
            if str(atom.residue.id) == resid and atom.name == aname:
                params = [ZN_K, ref_dist * 0.1, ZN_TOL * 0.1]  # nm units
                force.addBond(zn_idx, atom.index, params)
    
    system.addForce(force)
    print(f"  Added Zn²⁺ flat-bottom restraint: K={ZN_K} kcal/mol, tol={ZN_TOL} Å")
    print(f"  Reference ligand distances: {[d[1] for d in ZN_COORD]} Å")
    return force


def run_phase(simulation, n_steps, label):
    """Run a single equilibration phase."""
    print(f"\n  Running {label} ({n_steps} steps)...")
    simulation.step(n_steps)
    state = simulation.context.getState(getPositions=True, getEnergy=True)
    pe = state.getPotentialEnergy()
    print(f"  {label} complete. PE = {pe}")
    return state.getPositions()


def main(pdb_path, system_path, output_dir):
    output_dir = Path(output_dir)
    
    # Load PDB and system
    pdb = app.PDBFile(str(pdb_path))
    with open(system_path) as f:
        system = XmlSerializer.deserialize(f.read())
    
    # ===== Phase 1: NVT (100 ps) =====
    print("=" * 60)
    print("Phase 1: NVT equilibration (100 ps)")
    print("  T=300K, protein restraints k=5.0 kcal/mol/Å²")
    print("=" * 60)
    
    system_p1 = XmlSerializer.deserialize(open(system_path).read())
    # Add position restraints on protein heavy atoms
    from simtk.openmm import CustomExternalForce
    restraint = CustomExternalForce("0.5*K*(x-x0)^2 + 0.5*K*(y-y0)^2 + 0.5*K*(z-z0)^2")
    restraint.addGlobalParameter("K", 5.0 * 4184)  # kcal→J
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for i, atom in enumerate(pdb.topology.atoms()):
        if atom.element is not None and atom.element.symbol != 'H' and atom.residue.name != 'HOH':
            pos = pdb.positions[i]
            restraint.addParticle(i, [pos.x, pos.y, pos.z])
    system_p1.addForce(restraint)
    
    integrator_p1 = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
    sim_p1 = app.Simulation(pdb.topology, system_p1, integrator_p1)
    sim_p1.context.setPositions(pdb.positions)
    sim_p1.minimizeEnergy(maxIterations=500)
    positions_p1 = run_phase(sim_p1, 50000, "Phase 1")  # 100 ps @ 2fs
    
    # ===== Phase 2: NPT (1 ns) =====
    print("=" * 60)
    print("Phase 2: NPT equilibration (1 ns)")
    print("  T=300K, P=1atm, protein restraints k=1.0 kcal/mol/Å²")
    print("=" * 60)
    
    system_p2 = XmlSerializer.deserialize(open(system_path).read())
    system_p2.addForce(MonteCarloBarostat(1*atmosphere, 300*kelvin))
    restraint2 = CustomExternalForce("0.5*K*(x-x0)^2 + 0.5*K*(y-y0)^2 + 0.5*K*(z-z0)^2")
    restraint2.addGlobalParameter("K", 1.0 * 4184)
    restraint2.addPerParticleParameter("x0")
    restraint2.addPerParticleParameter("y0")
    restraint2.addPerParticleParameter("z0")
    for i, atom in enumerate(pdb.topology.atoms()):
        if atom.element is not None and atom.element.symbol != 'H' and atom.residue.name != 'HOH':
            pos = positions_p1[i]
            restraint2.addParticle(i, [pos.x, pos.y, pos.z])
    system_p2.addForce(restraint2)
    
    integrator_p2 = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
    sim_p2 = app.Simulation(pdb.topology, system_p2, integrator_p2)
    sim_p2.context.setPositions(positions_p1)
    sim_p2.minimizeEnergy(maxIterations=200)
    positions_p2 = run_phase(sim_p2, 500000, "Phase 2")  # 1 ns @ 2fs
    
    # ===== Phase 3: NPT + Zn²⁺ (500 ps) =====
    print("=" * 60)
    print("Phase 3: NPT with Zn²⁺ flat-bottom (500 ps)")
    print("  Protein restraints k=0.5 kcal/mol/Å²")
    print("  Zn²⁺ flat-bottom: K=10 kcal/mol, tol=0.3 Å")
    print("=" * 60)
    
    system_p3 = XmlSerializer.deserialize(open(system_path).read())
    system_p3.addForce(MonteCarloBarostat(1*atmosphere, 300*kelvin))
    
    # Reduced position restraints
    restraint3 = CustomExternalForce("0.5*K*(x-x0)^2 + 0.5*K*(y-y0)^2 + 0.5*K*(z-z0)^2")
    restraint3.addGlobalParameter("K", 0.5 * 4184)
    restraint3.addPerParticleParameter("x0")
    restraint3.addPerParticleParameter("y0")
    restraint3.addPerParticleParameter("z0")
    for i, atom in enumerate(pdb.topology.atoms()):
        if atom.element is not None and atom.element.symbol != 'H' and atom.residue.name != 'HOH':
            pos = positions_p2[i]
            restraint3.addParticle(i, [pos.x, pos.y, pos.z])
    system_p3.addForce(restraint3)
    
    # Zn²⁺ flat-bottom restraint
    add_zn_flat_bottom(system_p3, pdb.topology, positions_p2)
    
    integrator_p3 = LangevinIntegrator(300*kelvin, 1.0/picoseconds, 0.002*picoseconds)
    sim_p3 = app.Simulation(pdb.topology, system_p3, integrator_p3)
    sim_p3.context.setPositions(positions_p2)
    sim_p3.minimizeEnergy(maxIterations=200)
    positions_p3 = run_phase(sim_p3, 250000, "Phase 3")  # 500 ps @ 2fs
    
    # Save equilibrated state
    state_p3 = sim_p3.context.getState(getPositions=True, getVelocities=True, getParameters=True)
    with open(output_dir / 'equilibrated_state.xml', 'w') as f:
        f.write(XmlSerializer.serialize(state_p3))
    
    print(f"\n✓ Equilibration complete. State saved to {output_dir / 'equilibrated_state.xml'}")
    print("  Ready for production MD (200 ns).")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--pdb', required=True)
    parser.add_argument('--system', required=True)
    parser.add_argument('--output-dir', default='.')
    args = parser.parse_args()
    main(args.pdb, args.system, args.output_dir)
