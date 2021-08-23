# Computational protocol for gating single cell Deep Dye drop data

Analysis of the single cell level feature data was performed automatically with custom scripts Thresholds for cell death, G1, G2, S, and M-phase cells based on LDR, DNA content, EdU, and pH3 were set based on the heuristics described below

## A.	Classification of dead versus live cells based on LDR signal intensity
1.	LDR intensity values were log transformed [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L54)
2.	A kerned density estimate smoothing function was applied to the log transformed data (`seabon.kdeplot`)[[code]](https://github.com/datarail/DrugResponse/blob/master/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L40)
3.	Using the additive inverse of the smoothened data, the peak of the signal was identified. (`scipy.signal.find_peaks`). The corresponding location of the peak on the x-axis corresponded to the LDR intensity cutoff above which cells were considered LDR positive. [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L42)
4.	Based on empirical data, any peaks at log<sub>10</sub>LDR < 1.2 were excluded as erroneous peak detections [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L45)

<img src="https://github.com/datarail/DrugResponse/blob/master/python/Screen%20Shot%202021-08-23%20at%204.13.22%20PM.png" width="800" height="500" class="center">


## B.	Classification of cells with normal DNA content 
1.	DNA content values were log transformed [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L54)
2.	Cells identified as LDR positive in step A were excluded (dead cells)  and a kernel density smoothing function was applied to log-transformed data.[[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L255)
3.	A peak finding algorithm was applied to identify all peaks that had a minimal amplitude/height of greater than 10% of maximum 
4.	If only 2 peaks were detected, the minimum of their corresponding x-axis locations (i.e. DNA content) was defined as the approximate G1 peak location. The maximum was defined as the G2 peak location. [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L82)
5.	If more than 2 peaks were identified, the peak with the most surrounding DNA density was chosen as the G1 peak location (G1<sub>loc</sub>).
6.	To find the location of the G2 peak, the cells with DNA content <= G1 peak location were excluded and the remaining signal was used to identify the local maxima as corresponding to the G1 peak (G2<sub>loc</sub>)[[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L126)
7.	Based on empirical assessment, the inner and outer boundaries or gates (dg1 to dg 4) were applied [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L264) as follows:
<p style="margin-left: 200px">
dg<sub>1</sub> = G1<sub>loc</sub> – 1.5 * (G1<sub>loc</sub>  – G2<sub>loc</sub>) <br>
dg<sub>2</sub> = G1<sub>loc</sub>  – 0.9 * (G1<sub>loc</sub>  – G2<sub>loc</sub> ) <br>
dg<sub>3</sub> = G2<sub>loc</sub>  + 1.3 * (G1<sub>loc</sub>  – G2<sub>loc</sub> ) <br>
dg<sub>4</sub> = G2<sub>loc</sub>  + 2.2 * (G1<sub>loc</sub>  – G2<sub>loc</sub>) <br></p>

8.	Cells within the inner gates (dg2 < DNA content < dg3) were defined as having normal DNA content. Cells with DNA content between inner and outer left gate are subG1 (dg1 < DNA content < dg2) , cells with DNA content beyond inner right are defined as beyond G2 (DNA content > dg3). Cells with LDR positive status or with DNA content below inner left gate (DNA content < dg1) are defined as dead cells [[code]](https://github.com/datarail/DrugResponse/blob/399c25da761196cf6cc435c1aeaeeb74d917d2d1/python/cell_cycle_gating/dead_cell_filter_ldrint.py#L280)

## C.	Classification of cells with high EdU as S-phase cells [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L24)

1.	EdU intensity values were log transformed
2.	A kerned density estimate smoothing function was applied to the log transformed data (`seabon.kdeplot`).
3.	Using the additive inverse of the smoothened data, the peak of the signal was identified. (`scipy.signal.find_peaks`). The corresponding location of the peak on the x-axis corresponded to the LDR intensity cutoff above which cells were considered EdU high positive. 

## D.	Using DNA content and EDU signal to identify location of G1, G2 and S phase peak
1.	EdU intensity values an DNA content were log-transformed
2.	A 2D histogram EdU and DNA content was computed. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L366)
3.	MATLAB’s `imregional` function was used to identify regional maximas on the 2D plate [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L348)
4.	The regional maximas were used to define a set of candidate peaks for G1, S, and G2 phases. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L473)
5.	Using the individual signal intensity values from EdU and DNA content, the position of G1, S, and G2 peaks were identified using scipy’s peak detection algorithm on the smoothed log values. In the event of multiple peaks identified, the peak which overlapped with the candidate peaks identified in step 4 was selected as the most likely position of the G1, S and G2 foci. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L561)

<img src="https://github.com/datarail/DrugResponse/blob/master/python/Screen%20Shot%202021-08-23%20at%204.25.55%20PM.png" width="650" height="450" class="center">

## E.	Classification of cells in G1, G2, an S phase
1.	Cells with EdU content above EdU cutoff were categorized as being in the S-phase
2.	The remaining cells were carried forward for further classification in G1/G2 phase
3.	A normal distribution was fit to all cells within the local neighborhood of G1 location identified in Step D. The boundary between G1 and G2 cells (or S-phase dropout) was defined as X-axis point which lies at the 99% significance interval of the standard distribution. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L973)
4.	Similarly, a normal distribution was fit to all cells within the local neighborhood of G2 location (identified in Step D). The boundary between G2 and G1 cells (or S-phase dropout) was defined as the X-axis point point which lies at the 1% significance interval of the standard normal distribution.[[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L986)
5.	Cells whose DNA content fell between the boundaries defined in step 3 & 4  (if any) were identified as `S-phase dropout` cells. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/cellcycle_phases.py#L1060)

## F.	Classification of cells with high pH3 as M-phase cells
1.	pH3 intensity values were log transformed for all cells evaluated as alive in Step C8.
2.	A kerned density estimate smoothing function was applied to the log transformed data. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/ph3_filter.py#L46)
3.	Using the additive inverse of the smoothened data, the peak of the signal was identified. (scipy.signal.find_peaks). The corresponding location of the peak on the x-axis corresponded to the pH3 intensity cutoff above which cells were considered pH3 high positive. 
4.	Cells were reclassified as M-phase cells if they passed the criterion in Step 3. If not, they retained their classification as evaluated in Step E4-5. [[code]](https://github.com/datarail/DrugResponse/blob/da03b5e14f25021e250ea462d1cd98a9a609911f/python/cell_cycle_gating/ph3_filter.py#L121)

<img src="https://github.com/datarail/DrugResponse/blob/master/python/Screen%20Shot%202021-08-23%20at%204.22.30%20PM.png" width="450" height="400" class="center">