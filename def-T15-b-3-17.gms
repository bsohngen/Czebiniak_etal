* Revised temperature for preindustiral
* For def-T2-b-3-1

ifopt=1;

tatm.up(t)=1.5;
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

* use constraints used in other models for this analysis, not the original constraints.
delmiumax = 0.05;
miuup('1')= .095;
miuup('2')= .2;
miuup(t)$(t.val > 2) = 0.2+(delmiumax*(t.val-1));
miuup(t)$(t.val > 8) = limmiu2070;
miuup(t)$(t.val > 11) = limmiu2070;
miuup(t)$(t.val > 20) = limmiu2120;
miu.up(t) = miuup(t);

* Solve
solve CO2 maximizing UTILITY using nlp ;
solve CO2 maximizing UTILITY using nlp ;
solve CO2 maximizing UTILITY using nlp ;

*Post-Solution Parameter-Assignment

scc(t) = -1000*eco2eq.m(t)/(.00001+cc.m(t));
ppm(t)    = mat.l(t)/2.13;
abaterat(t) = abatecost.l(t)/y.l(t);
atfrac2020(t) = ((mat.l(t)-mat0)/(ccatot.l(t)+.00001-CumEmiss0  ));
atfrac1765(t) = ((mat.l(t)-mateq)/(.00001+ccatot.l(t)  ));
FORC_CO2(t) = fco22x*((log((MAT.l(t)/mateq))/log(2)));
tatm.up(t)=10;
