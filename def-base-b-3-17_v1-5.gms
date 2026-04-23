* Solve equations for base (low policy) case
* hold forest sequestration at 0

ifopt=0;
tatm.up(t)=15;
*turn forest on for v1, base policies with forest
forest=1;
*forcarb.lo(t) =0;
*forcarb.up(t) =100;


*miu.fx(t)$(t.val > 37) = 1;
*cprice.up(t)$(t.val < 38)=cpricebase(t);
cprice.lo(t)=0;

*miu.fx(t)=0;
delmiumax = 0.05;
miuup('1')= .6;
miuup('2')= .6;
miuup(t)$(t.val > 2) = 0.6+(delmiumax*(t.val-1));
miuup(t)$(t.val > 8) = limmiu2070;
miuup(t)$(t.val > 11) = limmiu2070;
miuup(t)$(t.val > 20) = limmiu2120;
miu.up(t) = miuup(t);

*change forest limiting parameters to 1
affadj1(t) =1;
adadj1(t) =1;
mgtadj1(t) =1;
cookadj1(t) =1;
noagadj1(t)=.1;

*original numbers
*affadj1(t) =1;
*adadj1(t) =1;
*mgtadj1(t) =1;
*cookadj1(t) =1;
*noagadj1(t)=.07;


*miu.fx(t)=0;
solve CO2 maximizing UTILITY using nlp ;
solve CO2 maximizing UTILITY using nlp ;
solve CO2 maximizing UTILITY using nlp ;

*post solution estimate
parameter cleak(t);
cleak(t) = cumaff.l(t)*pulse(t);

parameter mc2(t);
mc2(t)=expcost2*YGROSS.l(t)*COST1TOT(T)*(MIU.l(T)**(EXPCOST2-1));
parameter outputshare0(t);
outputshare0(t) =pbacktime(t)*sigmatot(t)/expcost2;
parameter miutest(t);
miutest(t) = 1-(ECO2E.l(t)/(sigma(t)*YGROSS.l(t) + eland(t)-forcarb.l(t)+ CO2E_GHGabateB(t)));
parameter co2dif(t);
co2dif(t) =((sigma(t)*YGROSS.l(t) + eland(t)-forcarb.l(t)+ CO2E_GHGabateB(t))-ECO2E.l(t));
parameter abateco2(t);
abateco2(t) =[MIU.l(t)*(sigma(t)*YGROSS.l(t) + eland(t)+ CO2E_GHGabateB(t))+forcarb.l(t)];
parameter miu2(t);
miu2(t) = miutest(t)/((sigma(t)*YGROSS.l(t) + eland(t)-forcarb.l(t))-ECO2E.l(t));
parameter mc2co2(t);
mc2co2(t) = mc2(t)/miu2(t);
parameter cpricedx(t);
cpricedx(t)= [((1/cdemand(t))*[MIU.l(t)*(sigma(t)*YGROSS.l(t) + eland(t)+ CO2E_GHGabateB(t))+forcarb.l(t)])**(-1/0.9)];

*Post-Solution Parameter-Assignment
scc(t) = -1000*eco2eq.m(t)/(.00001+cc.m(t));
atfrac1765(t) = ((mat.l(t)-mateq)/(.00001+ccatot.l(t)  ));
atfrac2020(t) = ((mat.l(t)-mat0)/(ccatot.l(t)+.00001-CumEmiss0  ));
ppm(t)    = mat.l(t)/2.13;
abaterat(t)=abatecost.l(t)/y.l(t);
FORC_CO2(t) = fco22x*((log((MAT.l(t)/mateq))/log(2)));

*cprice.up(t)=500;

