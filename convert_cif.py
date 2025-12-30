from ase.io import read, write
import numpy as np

# Read CIF
atoms = read('bulk.cif')

print(f"Atoms: {len(atoms)}")
print(f"Formula: {atoms.get_chemical_formula()}")
print(f"Cell: {atoms.cell.lengths()}")

# Get unique elements
elements = sorted(set(atoms.get_chemical_symbols()))
print(f"Elements: {elements}")

# Create SIESTA input
with open('Bulk.fdf', 'w') as f:
    f.write("# Generated from Bulk.cif\n")
    f.write("SystemName       Perovskite_bulk\n")
    f.write("SystemLabel      Bulk\n\n")
    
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
    f.write("""
    # ===== SCF Parameters =====
MeshCutoff              400 Ry            # Real-space mesh fineness for charge density - higher = more accurate but slower
PAO.BasisType           split             # Use split-valence basis set type for better accuracy
PAO.BasisSize           DZP               # Double-Zeta Polarized - good balance of accuracy vs speed
PAO.EnergyShift         0.03 eV           # Controls basis set range - smaller = larger basis = more accurate
XC.functional           GGA               # Generalized Gradient Approximation for exchange-correlation
XC.authors              PBE               # Perdew-Burke-Ernzerhof functional - good for most materials
MaxSCFIterations        500               # Maximum SCF cycles allowed - prevents infinite loops
SolutionMethod          diagon            # Diagonalization method - standard for most systems

# ===== SCF-CONSISTENT FIELD-MIXING =====
DM.MixingWeight                 0.02              # How much new density to mix in each SCF step - small = stable convergence
DM.NumberPulay                  3                 # Number of previous steps used in Pulay mixing - helps convergence
DM.Tolerance                    1.d-5             # Convergence criterion for density matrix changes
DM.Require.Energy.Convergence   T        # Also require energy convergence (not just density)
DM.Energy.Tolerance             1.e-5 eV          # Energy must change less than this between SCF steps
SCF.MixAfterConvergence         F                 # Don't continue mixing after convergence - saves time

# ===== K-point Sampling =====
%block kgrid_Monkhorst_Pack
 1  0  0  0.0                             # 4x4x4 k-point mesh for Brillouin zone sampling
 0  1  0  0.0                             # Higher numbers = better for metals, more accurate but slower
 0  0  1  0.0                             # Adjust based on cell size and material type
%endblock kgrid_Monkhorst_Pack

# ===== VARIABLE CELL RELAXATION =====
MD.TypeOfRun            CG                # Conjugate Gradient optimization - efficient for finding minimum
MD.NumCGsteps           50                 # **WARNING: SET TO 100+** - Number of relaxation steps (0 = no relaxation!)
MD.MaxForceTol          0.04 eV/Ang       # Stop when forces below this - determines how well relaxed structure is
MD.VariableCell         T                 # Allow lattice vectors to change - needed for full stress relaxation
MD.ConstantVolume       F                 # Allow volume to change - lets cell expand/contract naturally
MD.UseSaveXV            T                 # Save position/velocity info - useful for restarting
MD.UseSaveCG            T                 # Save CG history - helps continuation runs
MD.MaxStressTol         0.0010 eV/Ang**3  # Stop when stress below this - how well equilibrated the cell is
WriteMDHistory          T                 # Write MD/relaxation history - track progress
WriteMDXMol             T                 # Write XYZ trajectory file - visualize relaxation
MD.MaxCGDispl           0.02 Bohr         # Maximum displacement per step - prevents wild jumps

# ========== SPIN FIELD ==============
SpinPolarized           F                 # No spin polarization - use T for magnetic materials
FixSpin                 F                 # Don't fix total spin - only relevant if SpinPolarized=T
NonCollinearSpin        F                 # Spins aligned - use T for complex magnetic structures
DM.InitSpinAF           F                 # Don't initialize antiferromagnetic configuration

#========SAVING WAVE/BAND/EIGEN/KPOINTS/ANIMATION INFORMATION====
WriteKbands             F                 # Don't write band structure at every k-point - saves disk space
WriteBands              T                 # Write band structure data - useful for DOS/band plots
WriteCoorXmol           T                 # Write coordinates in XYZ format - easy visualization
WriteCoorStep           T                 # Write coordinates at each step - track relaxation
WriteKpoints            T                 # Write k-point information - useful for post-processing
WriteCoorCerius         T                 # Write in Cerius format - for specific visualization software
WriteHS                 T                 # Write Hamiltonian and overlap matrices - needed for some analyses
WriteForces             T                 # Write forces on atoms - check convergence quality
WriteMullikenPop        0                 # Write Mulliken population analysis - understand charge distribution
SaveHS                  T                 # Save H and S matrices to file - useful for restarts and analysis
XML.Write               T                 # Write XML output - structured data for parsing

# -- PSUEDOPOTENTIALS-EXTRAINFO --
WriteIonPlotFiles          F              # Don't write ion plotting files - not usually needed
WriteHirshfeldPop          F              # Don't write Hirshfeld populations - alternative to Mulliken
Atom.Debug.KB.Generation   F              # No debug output for Kleinman-Bylander projectors
SaveTotalCharge            T              # Save total charge density - useful for visualization
SaveTotalPotential         T              # Save total potential - useful for analysis
""")

print("\nGenerated Bulk.fdf")
print("\nElements found:", elements)
