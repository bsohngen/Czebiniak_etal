* Solve equations for optimal case

ifopt=1;
forest=1;
forcarb.lo(t)=0;
forcarb.up(t)=100;
forcarb.l(t) = 0.5;
cprice.lo(t) =0.001;


* Solve
solve CO2 maximizing UTILITY using nlp ;
solve CO2 maximizing UTILITY using nlp ;
solve CO2 maximizing UTILITY using nlp ;

*poast solution estimate
parameter mc2(t);
mc2(t)=expcost2*YGROSS.l(t)*COST1TOT(T)*(MIU.l(T)**(EXPCOST2-1));
parameter outputshare0(t);
outputshare0(t) =pbacktime(t)*sigmatot(t)/expcost2;
parameter miutest(t);
miutest(t) = 1-(ECO2E.l(t)/(sigma(t)*YGROSS.l(t) + eland(t)-forcarb.l(t)+ CO2E_GHGabateB(t)));
parameter co2dif(t);
co2dif(t) =((sigma(t)*YGROSS.l(t) + eland(t)-forcarb.l(t))+ CO2E_GHGabateB(t)-ECO2E.l(t))
parameter miu2(t);
miu2(t) = miutest(t)/((sigma(t)*YGROSS.l(t) + eland(t)-forcarb.l(t))-ECO2E.l(t));
parameter mc2co2(t);
mc2co2(t) = mc2(t)/miu2(t);





*Post-Solution Parameter-Assignment

scc(t) = -1000*eco2eq.m(t)/(.00001+cc.m(t));
ppm(t)    = mat.l(t)/2.13;
abaterat(t) = abatecost.l(t)/y.l(t);
atfrac2020(t) = ((mat.l(t)-mat0)/(ccatot.l(t)+.00001-CumEmiss0  ));
atfrac1765(t) = ((mat.l(t)-mateq)/(.00001+ccatot.l(t)  ));
FORC_CO2(t) = fco22x*((log((MAT.l(t)/mateq))/log(2)));

execute_unload "DICE23_opt_for";