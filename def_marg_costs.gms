* Add in marginal cost functions

PARAMETERS

         mcpaff1 marginal cost parameter 1 for afforestatation (forest from GTM)
         mcpaff2 marginal cost parameter 2 for afforestatation
         mcpaff3 marginal cost parameter 3 for afforestatation
         mcpad1 marginal cost parameter 1 for AD
         mcpad2 marginal cost parameter 2 for AD
         mcpad3 marginal cost parameter 3 for AD
         mcpmgt1 marginal cost parameter 1 for mgt
         mcpmgt2 marginal cost parameter 2 for mgt
         mcpmgt3 marginal cost parameter 3 for mgt
         mcpcook1 mc paramter 1 for cookstoves
         mcpcook2 mc parameter 2 for cookstoves
         mcpscs1 mc parameter 1 for soil carbon (from Roe et al.)
         mcpscs2 mc parameter 2 for soil carbon (from Roe et al.)
         mcpnoag1 mc param 1 for non ag non co2 (epa MAC report)
         mcpnoag2 mc param 2 for non ag non co2 (epa MAC report)
         mcpag1  mc param 1 for  ag non co2 (epa MAC report)
         mcpag2 mc param 2 for ag non co2 (epa MAC report)

         affadj1(t) adjustment for afforestation
         adadj1(t) adju for AD
         mgtadj1(t) adj for mgt
         cookadj1(t) adju for cookstoves
         scsadj1(t) adjustment for soil carbon
         noagadj1(t) adjustment for nonag non co2
         agadj1(t) adustment for ag non co2
         costadj(t) adjust costs
;

mcpaff1 = 2.77;
mcpaff2 = 0.870;
mcpaff3=-0.005;
mcpad1 = 4.276;
mcpad2 = 0.763;
mcpad3=-0.182;
mcpmgt1= 3.432;
mcpmgt2=0.875;
mcpmgt3=-0.276;
mcpcook1=102.20;
mcpcook2=0.150;
mcpscs1= 1144.967;
mcpscs2=0.1;

mcpnoag1=1870.79;
mcpnoag2=.12;
mcpag1 = 179.27;
mcpag2 =0.27;

affadj1(t) =.1;
adadj1(t) =.1;
mgtadj1(t) =.1;
cookadj1(t) =.1;
scsadj1(t)=0.2;
noagadj1(t)=.1;
agadj1(t)=.1;

*set this to 1 for most scenarios
costadj(t)=1;


scalar stove cookstove scalar 1 is yes /1/;

nonnegative variables
forcarb(t), affcarb(t), adcarb(t), mgtcarb(t), cookstv(t), scscarb(t),nagcarb(t), agcarb(t),nonco2(t), landcarb(t), totfcost(t), cprice_aff(t),
cprice_ad(t), cprice_mgt(t),cprice_ck(t), cprice_scs(t), cprice_ag(t);
*FORCARB(t)      Forest carbon sequestration (Gt CO2 per yr)
*cprice_aff(t)      forest carbon price for afforestation


equations
        forseq(t)        forest carbon sequestration cost function
         affseq(t)       afforestation
         adseq(t)        avoided deforestation
         mgtseq(t)       management
         cookseq(t)      cookstoves
         soilseq(t)      soil carbon sequestration
         nonagseq(t)     non ag non co2
         agseq(t)        ag non co2
         nonco2seq       non co2 sequestration total
         tfcost(t)       summing up costs
         landseq(t)      land sequestration - forest soil other ag
         ceq1(t), ceq2(t), ceq3(t),ceq4(t),ceq5(t),
        CUMFOR(T)       keep track of cumulative forest carbon for pulse
;


affseq(t)..      affcarb(t) =e=affadj1(t)*(1/costadj(t))*(exp(mcpaff1+mcpaff2*(log(CPRICE(T)$(fcons(t) eq 0) + cprice_aff(t)$(fcons(t) eq 1)+epsilon))+mcpaff3*(log((ord(t)-0.99)*5)))/1000)$(forest eq 1) +
                                         0$(forest eq 0);
adseq(t)..      adcarb(t) =e=adadj1(t)*(1/costadj(t))*(exp(mcpad1+mcpad2*(log(CPRICE(T)$(fcons(t) eq 0) + cprice_ad(t)$(fcons(t) eq 1)+epsilon))+mcpad3*(log((ord(t)-0.99)*5)))/1000)$(forest eq 1) + 0$(forest eq 0);
mgtseq(t)..     mgtcarb(t) =e=mgtadj1(t)*(1/costadj(t))*(exp(mcpmgt1+mcpmgt2*(log(CPRICE(T)$(fcons(t) eq 0) + cprice_mgt(t)$(fcons(t) eq 1)+epsilon))+mcpmgt3*(log((ord(t)-0.99)*5)))/1000)$(forest eq 1) + 0$(forest eq 0);
cookseq(t)..    cookstv(t) =e= cookadj1(t)*(1/costadj(t))*((mcpcook1*((CPRICE(T)$(fcons(t) eq 0) + cprice_ck(t)$(fcons(t) eq 1)+epsilon)**mcpcook2))/1000)$(forest eq 1) + 0$(forest eq 0);
forseq(t)..     forcarb(t)     =e= (affcarb(t) + adcarb(t) + mgtcarb(t)+cookstv(t)$(stove eq 1))$(forest eq 1) + 0$(forest eq 0);
soilseq(t)..    scscarb(t) =e= scsadj1(t)*(1/costadj(t))*((mcpscs1*((CPRICE(T)$(fcons(t) eq 0) + cprice_scs(t)$(fcons(t) eq 1)+epsilon)**mcpscs2))/1000)$(forest eq 1) + 0$(forest eq 0);
nonagseq(t)..   nagcarb(t) =e= (noagadj1(t)*(1/costadj(t))*((mcpnoag1*((CPRICE(T)+epsilon)**mcpnoag2))/1000)$(forest eq 1) + 0$(forest eq 0))$(nco2 eq 1) + 0$(nco2 eq 0);
agseq(t)..      agcarb(t) =e= (agadj1(t)*(1/costadj(t))*((mcpag1*((CPRICE(T)$(fcons(t) eq 0) + cprice_ag(t)$(fcons(t) eq 1)+epsilon)**mcpag2))/1000)$(forest eq 1) + 0$(forest eq 0))$(nco2 eq 1) + 0$(nco2 eq 0);
nonco2seq(t)..  nonco2(t) =e= (nagcarb(t) + agcarb(t))$(nco2 eq 1) + 0$(nco2 eq 0);
landseq(t)..    landcarb(t) =e= (forcarb(t) + scscarb(t) + agcarb(t))$(forest eq 1)+ 0$(forest eq 0);

*totfcost in billions $/yr
tfcost(t)..       totfcost(t) =e=  (1/1000)*(

                                mcpaff2*affcarb(t)*1000*exp((-mcpaff1/mcpaff2)+(1/mcpaff2)*log(affcarb(t)*1000+epsilon)-(mcpaff3/mcpaff2)*log(ord(t)-0.9))+
                                mcpad2*adcarb(t)*1000*exp((-mcpad1/mcpad2)+(1/mcpad2)*log(adcarb(t)*1000+epsilon)-(mcpad3/mcpad2)*log(ord(t)-0.9))+
                                mcpmgt2*mgtcarb(t)*1000*exp((-mcpmgt1/mcpmgt2)+(1/mcpmgt2)*log(mgtcarb(t)*1000+epsilon)-(mcpmgt3/mcpmgt2)*log(ord(t)-0.9))+
                                (1/((1/mcpcook2)+1))*[(cookstv(t)*1000)**((1/mcpcook2)+1)]*[1/((mcpcook1))]**((1/mcpcook2))+
                                 (1/((1/mcpscs2)+1))*[(scscarb(t)*1000)**((1/mcpscs2)+1)]*[1/((mcpscs1))]**((1/mcpscs2))+
                                 (1/((1/mcpnoag2)+1))*[(nagcarb(t)*1000)**((1/mcpnoag2)+1)]*[1/((mcpnoag1))]**((1/mcpnoag2))+
                                 (1/((1/mcpag2)+1))*[(agcarb(t)*1000)**((1/mcpag2)+1)]*[1/((mcpag1))]**((1/mcpag2))
                                 )$(forest eq 1) +
                                 0$(forest eq 0);

cumfor(t)..          cumaff(t)      =E= (forcarb(t)+scscarb(t))*5+cumaff(t-1)*(1-pulse(t-1));
ceq1(t)..            cprice_ad(t)=e= cprice_aff(t);
ceq2(t)..            cprice_mgt(t)=e= cprice_aff(t);
ceq3(t)..            cprice_ck(t)=e= cprice_aff(t);
ceq4(t)..            cprice_scs(t)=e= cprice_aff(t);
ceq5(t)..            cprice_ag(t)=e= cprice_aff(t);


*bounds
cprice_aff.up(t)=10000;
cprice_ad.up(t)=10000;
cprice_mgt.up(t)=10000;
cprice_ck.up(t)=10000;
cprice_scs.up(t)=10000;
cprice_ag.up(t)=10000;

