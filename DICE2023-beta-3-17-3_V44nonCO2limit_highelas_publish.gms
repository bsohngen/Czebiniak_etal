$ontext

This code contains the DICE2023-beta-3-17-3.gms model dated May 15, 2023
It runs the scenarios in the paper
Czebinkiak, RP, Langer, P, and Sohngen, B. 2026. "Forgotten Forests:
Strengthening corporate climate commit-ments with people, nature, and climate
impacts today"
The code requires additional include files also provided in the Github repository
https://github.com/bsohngen/Czebiniak_etal

This is a sensitivity test of the original model. This tests uses demand elasticity of -1
for the demand function for energy abatement.

$offtext

$title        May 15, 2023 (DICE2023-beta-3-17-3.gms)

set        t  Time periods (5 years per period)                     /1*101/

*added to model for c removal and solving
*base parameter for cmktdem =53.6
*high dem = 500
scalars  epsilon /1e-6/
         crem1 cremoval GtCO2 per year  /20/
         cremgrowth exogenous rate of growth of cremoval per year /0.03/
         forest forest on if forest =1 /1/
         cmktdem parameter in market demand /53.6/
         templimit templimit=1 if 1.5 or 2C /0/
         nco2limit nonco2 gas reductions in base if 1 /0/;
parameter cremoval(t);  cremoval(t) = 0;
*base demand = Paris forever =45 for periods 1, 47 for 2, and 49 for 3, then rising 1.5%, 0.4%, and 0.001%.
*high demand starting in 2025-2029; cdemand(1)=45; 2=100; 3=130 then 4%, 0.8%, and 0.001%.


parameter cdemand(t);  cdemand('1') = 45;
cdemand('2')=46;
cdemand('3')=47;
         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 4)+
                                 (cdemand(t-1)*((1.02)**5)$(ord(t) gt 3))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.00001)**5)$(ord(t) gt 25)
                 );

parameter delast;
delast=0.5;

*carbon offset adjusment factor
parameter coffadj(t);
coffadj(t) = 1;

*carbon pulse if offsets are released
parameter pulse(t); pulse(t)=0;

*cdemand = 53.6 initially
*include nonco2 gasses nco2=1
parameter nco2; nco2=1;
parameter fcons(t); fcons(t)=0;


PARAMETERS
** If optimal control
        ifopt    Indicator where optimized is 1 and base is 0        /1/

** Population and technology
        gama     Capital elasticity in production function        /.300    /
        pop0     Initial world population 2020 (millions)         /7752.9  /
        popadj   Growth rate to calibrate to 2050 pop projection  /0.145   /
        popasym  Asymptotic population (millions)                 /10825.  /
        dk       Depreciation rate on capital (per year)          /.100    /
        q0       Initial world output 2020 (trill 2019 USD)       /135.7   /
        A0       Initial level of total factor productivity       /5.84164 /
        gA0      Initial growth rate for TFP per 5 years          /0.082   /
        delA     Decline rate of TFP per 5 years                  /0.0072  /
        k0       Initial K 2020 for beta = 0.6 (trill 2019 USD)   / 302  /
** Emissions parameters and Non-CO2 GHG
        gsigma1   Initial growth of sigma (per year)                   / -0.015 /
        delgsig   Decline rate of gsigma per period                    /.96/
        asymgsig   Asympototic gsigma                                  /-.005/
        e0        Industrial emissions 2020 (GtCO2 per year)           / 37.56  /
        miu0      Emissions control rate historical 2020               / .05    /
        fosslim   Maximum cumulative extraction fossil fuels (GtC)     / 6000   /
        CumEmiss0 Cumulative emissions 2020 (GtC)                      / 633.5379/
* Climate damage parameters
        a10       Initial damage intercept                            /0      /
        a1        Damage intercept                                    /0      /
        a2base    Damage quadratic term rev 01-13-23                  /0.003467/
        a3        Damage exponent                                     /2.00   /
** Abatement cost
        expcost2  Exponent of control cost function                   / 2.6  /
        pback2050 Cost of backstop 2019$ per tCO2 2050                / 515.  /
        gback     Initial cost decline backstop cost per year         / -.012 /
        delgback  Decline factor of gback per period                  /.95/
        cprice0   Carbon price 2020 2019$ per tCO2                    / 6    /
        gcprice   Growth rate of base carbon price per year           /.01   /
** Limits on emissions controls
        limmiu2070
        limmiu2120
        delmiumax
** Preferences and timing
        betaclim                                                    / 0.6  /
        elasmu    Elasticity of marginal utility of consumption     / 0.9  /
        rhof      Riskfree real rate per year                       / .001 /
        rhok      Rate of risky social time preference per year     / .035 /
        prstp
** For redefinitions, not numerical
        a20       Initial damage quadratic term
        a2        Damage in program
        sig0      Carbon intensity 2020 (kgCO2 per output 2020 USD 2019 no policy)
** Scaling so that MU(C(1)) = 1 and objective function = PV consumption
        tstep       Years per Period                               / 5  /
        scale1      Multiplicative scaling coefficient             /0.009889 /
        scale2      Additive scaling coefficient                   /-7776.944399/ ;
** Other calibration parameters
        a2 = a2base;
        prstp = rhof+rhoK*betaclim;
* Program control variables
sets     tfirst(t), tlast(t), tearly(t), tlate(t);

PARAMETERS
        L(t)           Level of population and labor
        aL(t)          Level of total factor productivity
        sigma(t)       CO2-emissions output ratio
        sigmatot(t)    GHG-output ratio
        RR(t)          Average utility social discount rate
        gA(t)          Growth rate of productivity from
        gL(t)          Growth rate of labor and population
        gcost1         Growth of cost factor
        gsig(t)        Change in sigma (rate of decarbonization)
        eland(t)       Emissions from deforestation (GtCO2 per year)
        cost1tot(T)    Abatement cost adjusted for backstop and sigma
        pbacktime(t)   Backstop price 2019$ per ton CO2
        optlrsav       Optimal long-run savings rate used for transversality
        scc(t)         Social cost of carbon
        cpricebase(t)  Carbon price in base case
        photel(t)      Carbon Price under no damages (Hotelling rent condition)
        ppm(t)         Atmospheric concentrations parts per million
        atfrac2020(t)  Atmospheric share since 2020
        atfrac1765(t)  Atmospheric fraction of emissions since 1765
        abaterat(t)    Abatement cost per net output
        miuup(t)       Upper bound on miu
        gbacktime(t)   Decline rate of backstop price
;
** Dynamic parameter values
        L("1") = pop0; loop(t, L(t+1)=L(t););
        loop(t, L(t+1)=L(t)*(popasym/L(t))**popadj ;);
        gA(t)=gA0*exp(-delA*5*((t.val-1)));
        aL("1") = A0; loop(t, aL(t+1)=aL(t)/((1-gA(t))););
        RR(t) = 1/((1+prstp)**(tstep*(t.val-1)));
        optlrsav = (dk + .004)/(dk + .004*elasmu + prstp)*gama;
        cpricebase(t)= cprice0*(1+gcprice)**(5*(t.val-1));

        gbacktime(t)=gback*delgback**((t.val-1));
        pbacktime(t)=pback2050*exp(-5*(.01)*(t.val-7));
        pbacktime(t)$(t.val > 7) = pback2050*exp(-5*(.001)*(t.val-7));
        sig0 = e0/(q0*(1-miu0));
        sigma("1")=sig0;
        gsig(t)=min(gsigma1*delgsig **((t.val-1)),asymgsig);
        loop(t, sigma(t+1)=sigma(t)*exp(5*gsig(t)););
** Emissions limits
        limmiu2070 = 1;
        limmiu2120 = 1.1;
        delmiumax = 0.12;
        miuup('1')= .05;
        miuup('2')= .10;
        miuup(t)$(t.val > 2) = ( delmiumax*(t.val-1));
        miuup(t)$(t.val > 8) = 0.85+.05*(t.val-8);
        miuup(t)$(t.val > 11) = limmiu2070;
        miuup(t)$(t.val > 20) = limmiu2120;
** Include file for non-CO2 GHGs
$include Include\Nonco2-b-3-17.gms

* Program control definitions
        tfirst(t) = yes$(t.val eq 1);
        tlast(t)  = yes$(t.val eq card(t));

VARIABLES
        MIU(t)          Emission control rate GHGs
        C(t)            Consumption (trillions 2019 US dollars per year)
        K(t)            Capital stock (trillions 2019 US dollars)
        CPC(t)          Per capita consumption (thousands 2019 USD per year)
        I(t)            Investment (trillions 2019 USD per year)
        S(t)            Gross savings rate as fraction of gross world product
        RI(t)           Real interest rate (per annum)
        Y(t)            Gross world product net of abatement and damages (trillions 2019 USD per year)
        YGROSS(t)       Gross world product GROSS of abatement and damages (trillions 2019 USD per year)
        YNET(t)         Output net of damages equation (trillions 2019 USD per year)
        DAMAGES(t)      Damages (trillions 2019 USD per year)
        DAMFRAC(t)      Damages as fraction of gross output
        ABATECOST(t)    Cost of emissions reductions  (trillions 2019 USD per year)
        MCABATE(t)      Marginal cost of abatement (2019$ per ton CO2)
        CCATOT(t)       Total carbon emissions (GtC)
        PERIODU(t)      One period utility function
        CPRICE(t)       Carbon price (2019$ per ton of CO2)
        CPRICED(t)      demand carbon price
        CEMUTOTPER(t)   Period utility
        UTILITY         Welfare function
        CUMAFF(T)       add a possible pulse from forests in the future

;
NONNEGATIVE VARIABLES  MIU, TATM, MAT, MU, ML, Y, YNET, YGROSS, C, K, I;
EQUATIONS
*Emissions and Damages
        CCATOTEQ(t)      Cumulative total carbon emissions
        DAMFRACEQ(t)     Equation for damage fraction
        DAMEQ(t)         Damage equation
        ABATEEQ(t)       Cost of emissions reductions equation
        MCABATEEQ(t)     Equation for MC abatement
        CARBPRICEEQ(t)   Carbon price equation from abatement
        carbdemandeq(t)  Carbon demand equation for base scenario
        carbequil(t)     Equilibrium carbon equation
*Economic variables
        YGROSSEQ(t)      Output gross equation
        YNETEQ(t)        Output net of damages equation
        YY(t)            Output net equation
        CC(t)            Consumption equation
        CPCE(t)          Per capita consumption definition
        SEQ(t)           Savings rate equation
        KK(t)            Capital balance equation
        RIEQ(t)          Interest rate equation
* Utility
        CEMUTOTPEREQ(t)  Period utility
        PERIODUEQ(t)     Instantaneous utility function equation
        UTIL             Objective function
;

** Include file for DFAIR model and climate equations
$include Include\FAIR-beta-3-17_v2.gms
* include marginal cost equations for forests and non-co2
$include Include\def_marg_costs.gms

*templimit =1 only for the two temperature limit cases at the end otherwise 0
*nco2limit=1 when imposing nonco2 mitigation through MIU(t)
*if nco2limit=1, them templimit should be 0
templimit=0;
nco2limit=1;


** Equations of the model
**Emissions and Damages
 eco2eq(t)..          ECO2(t)        =E= (sigma(t)*YGROSS(t))*(1-(MIU(t)))+ eland(t)*(1-(MIU(t))*(templimit))-forcarb(t)+cumaff(t)*pulse(t) ;
 eindeq(t)..          EIND(t)        =E= (sigma(t)*YGROSS(t))*(1-(MIU(t)));
 eco2Eeq(t)..         ECO2E(t)       =E= (sigma(t)*YGROSS(t))*(1-(MIU(t)))+ CO2E_GHGabateB(t)*(1-(MIU(t))*(nco2limit))-nagcarb(t)-agcarb(t)+
                                                 eland(t)*(1-(MIU(t))*(templimit))-forcarb(t)+cumaff(t)*pulse(t);
 F_GHGabateEQ(t+1)..  F_GHGabate(t+1)=E= Fcoef2*F_GHGabate(t)+ Fcoef1*(CO2E_GHGabateB(t)*(1-(MIU(t))*(nco2limit))-nagcarb(t)-agcarb(t));


 ccatoteq(t+1)..      CCATOT(t+1)    =E= CCATOT(t) +  (ECO2(T)-cremoval(t))*(5/3.666) ;
 damfraceq(t) ..      DAMFRAC(t)     =E= (a1*(TATM(t)))+(a2*(TATM(t))**a3) ;
 dameq(t)..           DAMAGES(t)     =E= YGROSS(t) * DAMFRAC(t);
 abateeq(T)..         ABATECOST(T)   =E= YGROSS(T) * COST1TOT(T) * (MIU(T)**EXPCOST2);
 mcabateeq(t)..       MCABATE(t)     =E= pbacktime(t) * MIU(t)**(expcost2-1);
 carbpriceeq(t)..     CPRICE(t)      =E= pbacktime(t) * (MIU(t))**(expcost2-1);

*+CO2E_GHGabateB(t)*MIU(T)$(nco2limit eq 1) +CO2E_GHGabateB(t)$(nco2limit eq 0)

carbdemandeq(t)..    CPRICED(t)     =E= [((1/cdemand(t))*
                                         [(MIU(T))*sigma(t)*YGROSS(t)+CO2E_GHGabateB(t)*MIU(t)*(nco2limit)  + eland(t)
                                                 +(1/coffadj(t))*(forcarb(t)+nagcarb(t)+agcarb(t))])**(-1/delast)]$(ifopt eq 0)+
                                                 (pbacktime(t) * (MIU(t))**(expcost2-1))$(ifopt eq 1);
 carbequil(t)..       CPRICE(t)      =e= CPRICED(t);
*CPRICE(t)$(ifopt eq 1) +

**Economic variables
 ygrosseq(t)..        YGROSS(t)      =E= (aL(t)*(L(t)/1000)**(1-gama))*(K(t)**gama);
 yneteq(t)..          YNET(t)        =E= YGROSS(t)*(1-damfrac(t));
*totfcost divided by 1000 to turn into trillions$/yr
 yy(t)..              Y(t)           =E= YNET(t) - ABATECOST(t)-totfcost(t)/1000;
 cc(t)..              C(t)           =E= Y(t) - I(t);
 cpce(t)..            CPC(t)         =E= 1000 * C(t) / L(t);
 seq(t)..             I(t)           =E= S(t) * Y(t);
 kk(t+1)..            K(t+1)         =L= (1-dk)**tstep * K(t) + tstep * I(t);
 rieq(t+1)..          RI(t)          =E= (1+prstp) * (CPC(t+1)/CPC(t))**(elasmu/tstep) - 1;
**Utility and objective function
 cemutotpereq(t)..    CEMUTOTPER(t)  =E= PERIODU(t) * L(t) * RR(t);
 periodueq(t)..       PERIODU(t)     =E= ((C(T)*1000/L(T))**(1-elasmu)-1)/(1-elasmu)-1;
 util..               UTILITY        =E= tstep * scale1 * sum(t,  CEMUTOTPER(t)) + scale2 ;

* Ccntrol rate limits
miu.up(t) = miuup(t);
K.LO(t)         = 1;
C.LO(t)         = 2;
CPC.LO(t)       = .01;

*Control for terminal savings rate
set lag10(t) ;
lag10(t) =  yes$(t.val gt card(t)-10);
S.FX(lag10(t)) = optlrsav;
ri.fx(tlast) = .014;

* Initial conditions
ccatot.fx(tfirst) = CumEmiss0;
k.FX(tfirst)      = k0;
F_GHGabate.fx(tfirst) = F_GHGabate2020;


** Solution options
option iterlim = 99900;
option reslim = 99999;
option solprint = on;
option limrow = 0;
option limcol = 0;
model  CO2 /all/;

* Initialize with optimal run
ifopt=1;
solve CO2 maximizing UTILITY using nlp ;

parameter scenarioname;
scenarioname=1;

execute_unload "DICE23_opt";

**** STATMENTS FOR DEFINITIONS AND PUT STATEMENTS FOR SCENARIOS
*OPTIMAL no trees
$include Include\def-opt-b-3-17.gms
$include Include\put-b-3-17-3.gms
$include Include\put-opt-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_opt";

scenarioname=2;
*optimal with trees
$include Include\def-opt-b-3-17_for.gms
$include Include\put-b-3-17-3_for.gms
$include Include\put-opt-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_opt_wfor";

scenarioname=3;
* BASELINE WITH CURRENT LEVEL OF POLICY
$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base";

parameter eindfx(t); eindfx(t) = eind.l(t);
parameter miufx2(t); miufx2(t) = miu.l(t);

*base demand = Paris forever =45 for periods 1, 46 for 2, and 47 for 3, then rising 2%, 0.4%, and 0.001%.
*Base SBTi demand starting in 2025-2029; cdemand(1)=45; 2=72; 3=105, 4=175, 5=235, 6=305, 7=415 then 1%, 0.2%, and 0.0%.

*increase demand for offsets "increasing -2" scenario from SBTi worksheet


cdemand('1') = 45;
cdemand('2')=55;
cdemand('3')=75;
cdemand('4')=125;
cdemand('5')=150;
cdemand('6')=210;
cdemand('7')=280;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.001)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );
execute_unload "DICE23_base_hidem";
scenarioname=6;
* RERUN BASELINE WITH INCREASED POLICY
$include Include\def-base-b-3-17.gms

execute_unload "DICE23_base_hidem";
delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_hidem_x";


*SBTi demand with Scope 3 included

cdemand('1') = 50;
cdemand('2')=90;
cdemand('3')=185;
cdemand('4')=300;
cdemand('5')=500;
cdemand('6')=825;
cdemand('7')=1200;
*1200


         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.0134)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.0134)**5)$(ord(t) gt 9))$(ord(t) lt 20)+
                                 (cdemand(t-1)*((1.000)**5)$(ord(t) gt 19))
                );
cdemand(t)=cdemand(t)$(ord(t) lt 90)+2000$(ord(t) gt 89);

execute_unload "DICE23_base_SBTi_S3";
coffadj(t)=1;
scenarioname=10;

delast=0.5;
* RERUN BASELINE WITH MODERATED POLICY
$include Include\def-base-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_SBTi_S3";


scenarioname=11;
coffadj(t)=1;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_SBTi_S3_full-forest";


*Redo this in order to include advanced offsets by 2030
cdemand('1') = 50;
cdemand('2')=95;
cdemand('3')=300;
cdemand('4')=380;
cdemand('5')=615;
cdemand('6')=900;
cdemand('7')=1200;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.0134)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.0134)**5)$(ord(t) gt 9))$(ord(t) lt 20)+
                                 cdemand(t-1)*((1.000)**5)$(ord(t) gt 19)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 90)+2000$(ord(t) gt 89);

coffadj(t)=1;
scenarioname=14;

delast=0.5;
* RERUN BASELINE WITH MODERATED POLICY
$include Include\def-base-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi_S3_by2030";

scenarioname=15;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi_S3_by2030_full-forest";

*run this on the S31 scenario below SBTi 6Gt

cdemand('1') = 45*1.1;
cdemand('2')=50*1.5;
cdemand('3')=75*2;
cdemand('4')=125*2;
cdemand('5')=160*2.4;
cdemand('6')=225*2.82;
cdemand('7')=400*3.64;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.01676)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 91)+2000$(ord(t) gt 90);

landcarb.lo(t) = 0;
landcarb.up(t)=15;
fcons(t)=0;


forest=1;
coffadj(t)=1;
scenarioname=23;
delast=0.5;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5_emitleaking.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17_v1-5_emitleaking.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_halfemission_for_leaking2055_noTR";

*set coffadj to 2 to have a 2 to 1 trading ratio
coffadj(t)=2;
scenarioname=24;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5_emitleaking.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_halfemission_for_leaking2055";


pulse(t) =0;
coffadj(t)=1;

*SBTi S3_NT_Boundary-10-2050

cdemand('1') = 45*1.1;
cdemand('2')=50*1.5;
cdemand('3')=75*2;
cdemand('4')=125*2;
cdemand('5')=160*2.4;
cdemand('6')=225*2.82;
cdemand('7')=400*3.64;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.01676)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 91)+2000$(ord(t) gt 90);

*parameter eindfx(t); eindfx(t) = eind.l(t);

scenarioname=31;
* SBTi S2-10-20
delast=0.5;
$include Include\def-base-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms

$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi3-NTBoundary_10-2050";

scenarioname=32;
coffadj(t)=1;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi3-NTBoundary_10-2050-forest";

*SBTi S3_NT_Boundary-2030-2050


cdemand('1') = 45*1.1;
cdemand('2')=50*1.7;
cdemand('3')=75*3.1;
cdemand('4')=125*2.6;
cdemand('5')=160*2.8;
cdemand('6')=225*3.3;
cdemand('7')=400*3.5;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.01676)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 90)+2000$(ord(t) gt 89);

*parameter eindfx(t); eindfx(t) = eind.l(t);


scenarioname=34;
* SBTi S2-10-20
delast=0.5;
$include Include\def-base-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi3-NTBoundary_2030-2050";

scenarioname=35;
coffadj(t)=1;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi3-NTBoundary_2030-2050-forest";


*SBTi S2-2yrs taken from S27 above
cdemand('1') = 45*1.1;
cdemand('2')=50*1.35;
cdemand('3')=75*1.55;
cdemand('4')=125*1.55;
cdemand('5')=160*1.55;
cdemand('6')=225*1.5;
cdemand('7')=400*1.0;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.018)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.012)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 90)+2000$(ord(t) gt 89);

*parameter eindfx(t); eindfx(t) = eind.l(t);

scenarioname=37;
delast=0.5;
* SBTi S2-10-20

$include Include\def-base-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi2-2yrs_2";

scenarioname=38;
coffadj(t)=1;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

parameter landcarbfx(t);
landcarbfx(t) = landcarb.l(t);
parameter forcarbfx(t);
forcarbfx(t)=forcarb.l(t);
parameter scscarbfx(t);
scscarbfx(t)=scscarb.l(t);
parameter agcarbfx(t);
agcarbfx(t)=agcarb.l(t);


execute_unload "DICE23_SBTi2-2yrs_2_forest";


*eind.l(t) = 0;

*S38 stacked with S25

cdemand('1') = 45*1.1;
cdemand('2')=50*2;
cdemand('3')=75*2.4;
cdemand('4')=125*2.2;
cdemand('5')=160*2.4;
cdemand('6')=225*2.4;
cdemand('7')=400*2.1;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.018)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.01)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 90)+1900$(ord(t) gt 89);

*parameter eindfx(t); eindfx(t) = eind.l(t);


*S38 stacked with S31

cdemand('1') = 45*1.1;
cdemand('2')=50*1.9;
cdemand('3')=75*3.4;
cdemand('4')=125*3.6;
cdemand('5')=160*4.3;
cdemand('6')=225*5.2;
cdemand('7')=400*4.1;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.012)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 90)+2000$(ord(t) gt 89);

*parameter eindfx(t); eindfx(t) = eind.l(t);


scenarioname=40;
* stacked s38/s31
delast=0.5;

$include Include\def-base-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_stacked_s38_s31";


scenarioname=41;
coffadj(t)=1;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_stacked_s38_s31-forest";


scenarioname=42;
coffadj(t)=2;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_stacked_s38_s31-forest_2-1";



eind.l(t) = 0;

*S38 stacked with S31
*with forest only for S38

cdemand('1') = 45*1.1;
cdemand('2')=50*1.9;
cdemand('3')=75*3.4;
cdemand('4')=125*3.6;
cdemand('5')=160*4.3;
cdemand('6')=225*5.2;
cdemand('7')=400*4.1;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.012)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.008)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 90)+2000$(ord(t) gt 89);

cprice_ad.l(t)=cprice.l(t);
cprice_aff.l(t)=cprice.l(t);
cprice_mgt.l(t)=cprice.l(t);
cprice_ck.l(t)=cprice.l(t);
cprice_scs.l(t)=cprice.l(t);
cprice_ag.l(t)=cprice.l(t);

fcons(t)=1;

*parameter eindfx(t); eindfx(t) = eind.l(t);

landcarb.lo(t)=landcarbfx(t)*1;
landcarb.up(t)=landcarbfx(t)*1;

*forcarb.lo(t)=forcarbfx(t)*0.95;
*forcarb.up(t)=forcarbfx(t)*1.15;

*scscarb.lo(t)=scscarbfx(t)*0.95;
*scscarb.up(t)=scscarbfx(t)*1.15;

*agcarb.lo(t)=agcarbfx(t)*0.95;
*agcarb.up(t)=agcarbfx(t)*1.15;

*forcarb.fx(t)=forcarbfx(t);
*scscarb.fx(t)=scscarbfx(t);
*agcarb.fx(t)=agcarbfx(t);


coffadj(t)=1;
scenarioname=46;
* stacked s38/s25 restarted
delast=0.5;

$include Include\def-base-b-3-17_v1-5.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_stacked_s38_s31_woffset";


*run the carbon leakage/pulse scenarios  on the S38_s31 scenario
*run this on the S31 scenario below SBTi 6Gt


landcarb.lo(t) = 0;
landcarb.up(t)=15;
fcons(t)=0;


forest=1;
coffadj(t)=1;
scenarioname=47;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5_emitleaking.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_halfemission_for_leaking2055_noTR";


*set coffadj to 3 to account for 10% per 5 years leakage
coffadj(t)=2;
scenarioname=48;
* BASELINE WITH CURRENT LEVEL OF POLICY add full forest
$include Include\def-base-b-3-17_v1-5_emitleaking.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_halfemission_for_leaking2055";


pulse(t) =0;
coffadj(t)=1;

*increase demand for offsets "increasing -2" scenario from SBTi worksheet


cdemand('1') = 45*1.1;
cdemand('2')=50*1.35;
cdemand('3')=75*1.55;
cdemand('4')=125*1.55;
cdemand('5')=160*1.55;
cdemand('6')=225*1.5;
cdemand('7')=400*1.0;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.017)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.017)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

*parameter eindfx(t); eindfx(t) = eind.l(t);

scenarioname=49;
* SBTi S2-10-20
delast=0.5;

$include Include\def-base-b-3-17_v1-5.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_SBTi2-2yrs_wfor";

pulse(t) =0;
coffadj(t)=1;


cdemand('1') = 10;
cdemand('2')=25;
cdemand('3')=50;
cdemand('4')=65;
cdemand('5')=75;
cdemand('6')=85;
cdemand('7')=95;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.02)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.02)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 91)+2000$(ord(t) gt 90);

*parameter eindfx(t); eindfx(t) = eind.l(t);

pulse(t) =0;
coffadj(t)=1;
delast=0.5;

scenarioname=50;
$include Include\def-opt-b-3-17.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-opt-b-3-17.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_nocontrols";


pulse(t) =0;
coffadj(t)=1;

*increase demand for offsets "increasing -2" scenario from SBTi worksheet


cdemand('1') = 10;
cdemand('2')=25;
cdemand('3')=50;
cdemand('4')=65;
cdemand('5')=75;
cdemand('6')=85;
cdemand('7')=95;

         loop(t,cdemand(t)=    cdemand(t)$(ord(t) lt 8)+
                                 (cdemand(t-1)*((1.02)**5)$(ord(t) gt 7))$(ord(t) lt 10)+
                                 (cdemand(t-1)*((1.02)**5)$(ord(t) gt 9))$(ord(t) lt 26)+
                                 cdemand(t-1)*((1.0)**5)$(ord(t) gt 25)
                 );

cdemand(t)=cdemand(t)$(ord(t) lt 91)+564$(ord(t) gt 90);

*parameter eindfx(t); eindfx(t) = eind.l(t);

scenarioname=51;
delast=0.5;

* SBTi S2-10-20
$include Include\def-base-b-3-17_v1-5.gms

delast=1;

cdemand(t)=  [(MIU.l(T))*sigma(t)*YGROSS.l(t)+CO2E_GHGabateB(t)*MIU.l(t)*(nco2limit)  + eland(t)
              +(1/coffadj(t))*(forcarb.l(t)+nagcarb.l(t)+agcarb.l(t))]/(CPRICED.l(t)**(-delast));

$include Include\def-base-b-3-17_v1-5.gms
$include Include\put-base-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_nocontrols_wfor";

* BASELINE WITH CURRENT LEVEL OF POLICY add adjusted forest
$include Include\def-base-b-3-17_v1_SBTi.gms
$include Include\put-base-b-3-17_SBTi.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_base_SBTi";

*reset EIND(t);
EIND.LO(T) = -100;
EIND.UP(T) =400;

$ontext;
$offtext;


forest=0;
templimit=1;
* 2 DEGREE LIMIT
$include Include\def-T2-b-3-17.gms
$include Include\put-T2-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_T2_no-forest";

forest=0;
* 1.5 DEGREE LIMIT
$include Include\def-T15-b-3-17.gms
$include Include\put-T15-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_T15_no-forest";


$ontext;

* 2 DEGREE LIMIT with trees
$include Include\def-T2-b-3-17_wtree.gms
$include Include\put-T2-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_T2_full-forest";

* 2 DEGREE LIMIT with trees but low uptake of offsets
$include Include\def-T2-b-3-17_wtree_low.gms
$include Include\put-T2-b-3-17.gms
$include Include\put_list_module-b-3-17_v2n.gms

execute_unload "DICE23_T2_forest-lowuptake";

$offtext;
*DISPLAY FOR MAJOR VARIABLES
option decimals = 5;
display cc.m,kk.m,cost1tot, pbacktime, sigmatot,miuup;
display gbacktime,gsig,sigma,s.l,k.l, eco2.l, eind.l,eco2e.l;
*display miu.l, forc.l, mat.l, tatm.l,scc,ri.l,s.l,k.l;
display  ifopt, elasmu, prstp, k0, betaclim,rhok,rhof,k0,utility.l;
