This repository contains data and code for 
Czebiniak, R.P., Langer, P., and Sohngen, B. 2026 " Forgotten Forests: Strengthening corporate climate commitments with people, nature, and climate impacts today"
The code and data will be available once the paper is published.

This code must be run with the DICE23 model developed for the paper Barrage, L. and W. Nordhaus.2024. Policies, projections, and the social cost of carbon: Results from the DICE-2023 model. PNAS 121(13) e2312030121
The base code for DICE23 are available at: https://bit.ly/3TwJ5nO

For this analysis, new equations have been included in the DICE23 model. Some of the new equations are inserted into the model via "include" statements in GAMS. These "include" files are provided in this GitHub repository and must be used in conjunction with the new DICE23 gams code for this analysis.

The new base gams code is "DICE2023-beta-3-17-3_V44nonCO2limit_publish.gms"
The new or updated "include" files are
	FAIR-beta-3-17_v2.gms
	def_marg_costs.gms
	put_list_module-b-3-17_v2n.gms
	def-opt-b-3-17.gms
	def-opt-b-3-17_for
	def-base-b-3-17.gms
	def-base-b-3-17_v1-5.gms
	def-base-b-3-17_v1-5_emitleaking.gms 
	def-base-b-3-17_v1_SBTi.gms
	def-T2-b-3-17.gms
	def-T15-b-3-17.gms
	def-T2-b-3-17_wtree.gms
	def-T2-b-3-17_wtree_low.gms

"DICE2023-beta-3-17-3_V44nonCO2limit_highelas_publish.gms" sets demand elasticity equal to -1.
"DICE2023-beta-3-17-3_V44nonCO2limit_lowelas_publish.gms" sets demand elasticity equal to -0.25.



All scenarios in the code are numbered. the numbers are provided below so users can associate them with the scenarios in Table 2 of the paper. 

Table 2, with scenario numbers

Scenario Shorthand	Description 
Baseline/Paris Forever:	Barrage and Nordhaus (2024) Paris Forever scenario (scenario 3 in DICE code)

SBTi 2Gt Reference:	Scenario includes 2 Gt CO2e of voluntary emission reduction commitments in 2022 plus 0.5 Gt CO2e/yr new commitments added. Commitments cut emissions 50% over 10 years and achieve net zero by 2050 (scenario 6).

SBTi 8 Gt 	Scenario includes scope 3 emissions with 8 Gt CO2e of commitments in 2022 plus 2 Gt CO2e/yr new commitments. Commitments cut emissions 50% in 10 years and achieve zero by 2050 (scenario 10 no offsets; scenario 11 with offsets).

SBTi 8Gt by 2030	Scenario includes estimated scope 3 emissions with 8 Gt CO2e  of commitments in 2022 plus 2 Gt CO2e /yr uptake. Commitments are to halve emissions of commitments before 2030 by 2030, and for all commitments to be cut to net zero by 2050 (scenario 14 no offsets; scenario 15 with offsets).


SBTi 6 Gt 	Scenario includes estimated 67% of scope 3 emissions with 6Gt CO2e of commitments in 2022 plus 1.5Gt CO2e/yr uptake with 10 years to cut emissions in half and achieve zero by 2050 (scenario 31 no offsets; scenario 32 with offsets)


SBTi 6 Gt by 2030	Scenario includes estimated 67% of scope 3 emissions with 6Gt CO2e of commitments in 2022 as starting point,  and 1.5 CO2e /yr uptake with emissions halved by 2030 and zero by 2050 (scenario 34 no offsets; scenario 35 with offsets). 

New Nature Initiative 	Scenario includes 2 Gt CO2e of voluntary emission reduction commitments in 2022 plus 0.5 Gt CO2e/yr new commitments added. Commitments cut emissions to zero over two years (scenario 38 new nature alone; scenario 41 stacked with SBTi 6 Gt; scenario 42 stacked with SBTi 6Gt and 2:1 trading ratio; scenario 46 stacked with SBTi 6 Gt offsets only in new nature initiative). 

scenarios 23 and 24 in code are the scenarios with 1% per year leakage and 1% per year leakage plus the trading ratio.




