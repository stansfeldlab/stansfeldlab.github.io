# Placement check: CCD2MD systems against the simulations (26 December 2026)

1,610 entries have both a CCD2MD DPPC system and a MemProtMD simulation; 1,556 could be compared residue by residue.
253 differ by more than 5 A in depth (median over the residues in the membrane). They are in the .tsv beside this file.

Which one is wrong is judged from the residues within 13 A of the bilayer centre: mean Kyte-Doolittle hydropathy, less
8 times the charged fraction (Lys, Arg, Asp, Glu). A difference of more than 0.4 decides; among the 838 pairs that
agree within 3 A, 2% differ by that much, so the verdicts are leads to look at, not proof.

- CCD2MD looks wrong: 64, of which 61 were built before 26 December with MemPrO's shortened search (-ng 5 -ni 15) and
  no pose check (issue 228). Of ten entries tried again, nine from the CCD2MD list and one where the simulation looks
  wrong (9E65), the full search found a lower energy than the published pose in eight.
- Simulation looks wrong: 25.
- Unclear: 164.
