#!/usr/bin/env python3
"""
Convert CIF/XYZ to SIESTA input with custom system names
Modified to ask for system name each time
"""

from ase.io import read, write
import numpy as np
import sys

# ========== USER INPUT SECTION ==========
print("="*60)
print("SIESTA Input File Generator")
print("="*60)

# Get input file
if len(sys.argv) > 1:
    input_file = sys.argv[1]
else:
    input_file = input("Enter input file name (CIF/XYZ): ").strip()
    if not input_file:
        input_file = 'Si-Silicon.cif'  # Default
        print(f"Using default: {input_file}")

# Get system name
system_name = input("Enter SystemName (e.g., MAPbI3_slab): ").strip()
if not system_name:
    system_name = "Perovskite_bulk"
    print(f"Using default: {system_name}")

# Get system label (for output files)
system_label = input("Enter SystemLabel (e.g., relax_run1): ").strip()
if not system_label:
    system_label = "Bulk"
    print(f"Using default: {system_label}")

# Get output filename
output_file = input("Enter output .fdf filename (default: Bulk.fdf): ").strip()
if not output_file:
    output_file = "Bulk.fdf"

print("="*60)
print(f"Reading: {input_file}")
print(f"SystemName: {system_name}")
print(f"SystemLabel: {system_label}")
print(f"Output: {output_file}")
print("="*60)

# Read structure
try:
    atoms = read(input_file)
except Exception as e:
    print(f"Error reading file: {e}")
    sys.exit(1)

print(f"\nStructure Info:")
print(f"  Atoms: {len(atoms)}")
print(f"  Formula: {atoms.get_chemical_formula()}")
print(f"  Cell: {atoms.cell.lengths()}")

# Get unique elements
elements = sorted(set(atoms.get_chemical_symbols()))
print(f"  Elements: {elements}")

# Create SIESTA input
with open(output_file, 'w') as f:
    f.write(f"# Generated from {input_file}\n")
    f.write(f"# Date: {np.datetime64('today')}\n")
    f.write(f"SystemName       {system_name}\n")
    f.write(f"SystemLabel      {system_label}\n\n")
    
    # Species
    f.write(f"NumberOfAtoms    {len(atoms)}\n")
    f.write(f"NumberOfSpecies  {len(elements)}\n\n")
    
    f.write("%block ChemicalSpeciesLabel\n")
    for i, elem in enumerate(elements, 1):
        atomic_number = atoms[atoms.symbols == elem][0].number
        f.write(f"  {i:2d}  {atomic_number:3d}  {elem}\n")
    f.write("%endblock ChemicalSpeciesLabel\n\n")
    
    # Lattice
    cell = atoms.get_cell()
    f.write("LatticeConstant 1.0 Ang\n")
    f.write("%block LatticeVectors\n")
    for vec in cell:
        f.write(f"  {vec[0]:12.6f}  {vec[1]:12.6f}  {vec[2]:12.6f}\n")
    f.write("%endblock LatticeVectors\n\n")
    
    # Coordinates
    f.write("AtomicCoordinatesFormat Fractional\n")
    f.write("%block AtomicCoordinatesAndAtomicSpecies\n")
    
    scaled = atoms.get_scaled_positions()
    symbols = atoms.get_chemical_symbols()
    
    for i, (pos, sym) in enumerate(zip(scaled, symbols)):
        species_num = elements.index(sym) + 1
        f.write(f"  {pos[0]:12.6f}  {pos[1]:12.6f}  {pos[2]:12.6f}  {species_num:2d}  # {sym}\n")
    
    f.write("%endblock AtomicCoordinatesAndAtomicSpecies\n\n")
    
    # DFT Parameters
    f.write("""# ===== SCF Parameters =====
MeshCutoff              400 Ry            # Real-space mesh fineness
PAO.BasisType           split             # Split-valence basis set
PAO.BasisSize           DZP               # Double-Zeta Polarized
PAO.EnergyShift         0.03 eV           # Basis set range control
XC.functional           GGA               # Exchange-correlation functional
XC.authors              PBE               # PBE functional
MaxSCFIterations        500               # Max SCF cycles
SolutionMethod          diagon            # Diagonalization method

# ===== SCF FIELD-MIXING =====
DM.MixingWeight                 0.02      # Density mixing weight
DM.NumberPulay                  3         # Pulay mixing history
DM.Tolerance                    1.d-5     # Density convergence
DM.Require.Energy.Convergence   T         # Require energy convergence
DM.Energy.Tolerance             1.e-5 eV  # Energy convergence
SCF.MixAfterConvergence         F         # Stop mixing after convergence

# ===== K-point Sampling =====
%block kgrid_Monkhorst_Pack
 4  0  0  0.0                             # 4x4x4 k-point mesh
 0  4  0  0.0                             # Adjust for your system
 0  0  4  0.0                             # Higher = more accurate
%endblock kgrid_Monkhorst_Pack

# ===== GEOMETRY OPTIMIZATION =====
MD.TypeOfRun            CG                # Conjugate Gradient
MD.NumCGsteps           50                # Number of steps (change to 100+ for full relax)
MD.MaxForceTol          0.04 eV/Ang       # Force convergence
MD.VariableCell         T                 # Allow cell relaxation
MD.ConstantVolume       F                 # Allow volume change
MD.UseSaveXV            T                 # Save for restart
MD.UseSaveCG            T                 # Save CG history
MD.MaxStressTol         0.0010 eV/Ang**3  # Stress convergence
WriteMDHistory          T                 # Track optimization
WriteMDXMol             T                 # XYZ trajectory
MD.MaxCGDispl           0.02 Bohr         # Max displacement per step

# ========== SPIN OPTIONS ==============
SpinPolarized           F                 # No spin polarization
FixSpin                 F                 # Don't fix spin
NonCollinearSpin        F                 # Collinear spins
DM.InitSpinAF           F                 # No antiferromagnetic init

#======== OUTPUT FILES ========
WriteKbands             F                 # Don't write all k-bands
WriteBands              T                 # Write band structure
WriteCoorXmol           T                 # XYZ format output
WriteCoorStep           T                 # Track each step
WriteKpoints            T                 # K-point info
WriteCoorCerius         T                 # Cerius format
WriteHS                 T                 # Hamiltonian matrix
WriteForces             T                 # Force output
WriteMullikenPop        1                 # Mulliken charges
SaveHS                  T                 # Save matrices
XML.Write               T                 # XML output

# -- ADDITIONAL OPTIONS --
WriteIonPlotFiles          F              # No ion plots
WriteHirshfeldPop          F              # No Hirshfeld
Atom.Debug.KB.Generation   F              # No KB debug
SaveTotalCharge            T              # Save charge density
SaveTotalPotential         T              # Save potential
""")

print(f"\n✓ Successfully generated {output_file}")
print(f"✓ SystemName: {system_name}")
print(f"✓ SystemLabel: {system_label}")
print(f"✓ Total atoms: {len(atoms)}")
print(f"✓ Elements: {', '.join(elements)}")
print("\nIMPORTANT REMINDERS:")
print("  - Check MD.NumCGsteps (currently 50)")
print("  - Verify k-point mesh for your system")
print("  - Add pseudopotential files to directory")
print("  - Set MD.VariableCell=F if constraining atoms")
print("="*60)
