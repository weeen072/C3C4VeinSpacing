## Aims and model variables

### This program aims to simulate typical monocot vein patterning with different levels of SHR-SCR and auxin, where:

   The SHR-SCR module 1) promotes MC growth and division, and 2) inhibits vein formation by inhibiting auxin synthesis.

   SG (substrate for growth) comes from veins and diffuses to outer layers to support cell growth and division.

   Auxin is produced by ground meristem cells and diffuses to sinks (veins) with a concentration gradient. It 1) promotes vein formation, and 2) inhibits MC growth and division.


### Variables: (SHR, SCR, Auxin, SG)
   
   synthesis rate
   
   degradation rate
   
   diffuse rate


## Run commands 

Simulate wild-type rice: python leafDevSimulator.py 3 3 0.5

Simulate shr mutant rice: python leafDevSimulator.py 1.5 3 0.5

Simulate scr mutant rice: python leafDevSimulator.py 3 0.6 0.5

Simulate SHR-overexpressing rice: python leafDevSimulator.py 9 3 0.5

Simulate wild-type rice with external auxin addition: python leafDevSimulator.py 3 3 1.5

Simulate SHR-overexpressing rice with external auxin addition: python leafDevSimulator.py 9 3 1.5

Simulate wild-type maize: python leafDevSimulator.py 6 6 2.5

Simulate shr mutant maize: python leafDevSimulator.py 1.5 6 2.5

Simulate scr mutant maize: python leafDevSimulator.py 6 1.2 2.5

Simulate SHR-overexpressing maize: python leafDevSimulator.py 30 6 2.5
