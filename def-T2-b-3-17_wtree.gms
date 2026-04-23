* Revised temperature for preindustiral
* For def-T2-b-3-1

ifopt=1;

*turn forest on for v1, base policies with forest
forest=1;
forcarb.lo(t) =0;


*miu.fx(t)$(t.val > 37) = 1;
*cprice.up(t)$(t.val < 38)=cpricebase(t);
cprice.lo(t)=0;

tatm.up(t)=2.0;

*change forest limiting parameters to 1
*affadj1 =1;
*adadj1 =1;
*mgtadj1 =1;
*cookadj1 =1;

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

tatm.up(t)=15;
