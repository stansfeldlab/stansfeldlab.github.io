# Placement check: CCD2MD systems against the simulations (26 December 2026)

**Correction, 27 December: "CCD2MD looks wrong" below overcounts misplaced proteins.** Depth was measured from one flat
midplane, but the membrane in many of these older builds is strongly bent. Phosphate heights within a leaflet spread
by more than 6 A in 30 of the 64 and more than 10 A in 16, against a median of 2.5 A and none above 6 A in the 809 systems built for new
entries. Measured from the lipids beside each residue, and against OPM's positions where it has the entry (53 of the
64), 26 differ by more than 4 A rather than 46; the largest are 5C78, 4B7O, 5T3R and 5JGP. MemPrO's own published pose
is close to OPM in most of these (1Y5N 3.0 A, 5JGP 0.2 A), so the bend, and part of the shift in depth, come from the
MemPrOD deformation step after it, not from the MemPrO search. Whether today's version fixes them has not been tested.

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
