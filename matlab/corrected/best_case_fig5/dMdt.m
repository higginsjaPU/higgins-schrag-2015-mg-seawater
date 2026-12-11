function dJdt = dMdt(t,J)
% CORRECTED copy (2026). Changes are marked 'CORRECTED'; see README.md. Unmodified original in matlab/original/

rho = 1030;

global V K Trans Aoc Temp Press Sal Weath Outgas Carb Hydro isorat Isotope SST W_const HySrCa Tgrad WsMGCA WcMGCA WsSRCA WcSRCA fDISS_so Sr8886

% J(1-2)   MALK      V = [Vatm', Vs', Vd'];
% J(3-4)   MTCO2     Temp = [Ts, Td];
% J(5-8)   MCA       Sal = [Ss,Sd];
% J(9-14)  MMG       K = [Kh' K1' K2' K1s' KspC' Kw']
% J(15-18) MSR
% J(19)    Outgas
% J(20-27) Weath
% J(28-29) Dol       Trans = [U];
% J(30-44) Isotope   Carb = [kp np kd nd DOm XMg XSR];
% J(45-48) Hydro     Hydro = [HlCA(45) HhCA(46) HlMG(47) HhMg(48)];
% J(49) Ksilicate    Weath = [WcCA(20) WsCA(21) WcMG(22) WsMG(23) WcSR(24) WsSR(25) WcALK(26) WsALK(27)];
%                    Isotope = [d26carbW(30) d26silW(31) ep26clay(32)
%                    ep26carb(33) ep26dol(34) d44carbW(35) d44silW(36) d44hydro(37) d44dol(38) ep44carb(39) ep44dol(40) d8786carbW(41) d8786silW(42) d8786hydro(43) d8786carbP(44)];
%


dJdt = zeros(84,1);

% Calculate pH in the surface box from ALK, TCO2

A = J(1) + J(1)*(V(1)/(J(40)*V(2))); 
B = J(1)*J(41) - J(3)*J(41); 
C = J(1)*J(41)*J(42) - 2*J(3)*J(41)*J(42); 
Hs = (-B + sqrt(B^2-4*A*C))/(2*A);

CO3s = (J(41)*J(42)/(Hs^2))*J(3)/(V(1)/J(40) + V(2) + V(2)*J(41)/Hs + V(2)*J(41)*J(42)/Hs^2);
pCO2s = CO3s*Hs^2/(J(40)*J(41)*J(42));
HCO3s = CO3s*Hs/J(42);
CO2s = HCO3s*Hs/J(41);
TCO2s = CO3s + HCO3s + CO2s;

A1 = J(2); 
B1 = J(2)*J(47) - J(4)*J(47); 
C1 = J(2)*J(47)*J(48) - 2*J(4)*J(47)*J(48); 

Hd = (-B1 + sqrt(B1^2-4*A1*C1))/(2*A1);

CO2d = (J(2)/V(3))/(J(47)/Hd + 2*J(47)*J(48)/Hd^2);
HCO3d = CO2d*J(47)/Hd;
CO3d = HCO3d*J(48)/Hd;
TCO2d = CO3d + HCO3d + CO2d;

Precip = 10*0.5*J(31)*((J(5)/V(2))*CO3s/J(44)-1)^2;                % in mol C


if t < 1e5;
    Diss = 0;
else
    Diss = 10*0.5*J(33)*(1-((J(6)/V(3))*CO3d/J(50)))^2;      % in mol C
end;

tempT = 5*log(pCO2s/280e-6)+12;

Corg = 2500e12; 

% Calculate surface temperature from pCO2;

% --------------------------------------------CaCO3 cycle (Mg,Sr)----------

dJdt(31) = 0; %kp
dJdt(32) = 0; %kps
dJdt(33) = 0; %kd
dJdt(34) = 0; %DOm
dJdt(35) = 0; %XMg
dJdt(36) = 0; %XSr

% -------------------------------------------Dolomite precipitation--------

dJdt(37) = 0;

%if t < 2.1e7;
%    dJdt(38) = 0;
%elseif t < 2.47e7
%    dJdt(38) = -J(38)*(6.5*1/1e7);
%elseif t < 2.49e7
%    dJdt(38) = 0;
%elseif t < 2.55e7
%    dJdt(38) = +J(38)*(4.9*1/2e6);
%elseif t < 2.68e7
%    dJdt(38) = -J(38)*(0.4*1/2e6);
%else
%    dJdt(38) = +J(29)*(0.4*1/2e6);
%end

if t < 2.50e7;
    dJdt(38) = 0;
elseif t < 2.55e7;
    dJdt(38) = 0; %+0.5*J(38)/6e5;
elseif t < 2.65e7
    dJdt(38) =  0; %-J(38)/15e5;
else
    dJdt(38) = 0; %-J(38)*.1/40e5;
end;

% -----------------------------------Silicate Weathering Feedback----------

dJdt(39) = 0; %
if t < 2e7;
    dJdt(39) = 0;
elseif t < 2.22e7;
    dJdt(39) = 0; %-J(39)/180e5;
elseif t < 2.75e7
    dJdt(39) = 0; %+J(39)*0.5/42e5;
else
    dJdt(39) = 0;
end;

% -------------------------------------------Carbonate Equilibria Constants

Tgrad = 10;  % temperature gradient in the ocean

R = 83.131;  % gas constant

%Kh surface ocean

if t < 1e3;
    dJdt(40) = 0;
else 
    dJdt(40) = (exp(9345.17./(tempT+273.15)-60.2409+23.3585.*log((tempT+273.15)./100)+Sal(1).*(0.023517-0.00023656.*(tempT+273.15)+0.0047036.*((tempT+273.15)./100).^2))) - J(40,1);
end

%K1 surface ocean

if t < 1e3;
    dJdt(41) = 0;
else 
    tmpk1np = 0.0846834.*Sal(1)-0.00654208.*(Sal(1)).^(3/2)+log(1-0.001005.*Sal(1));
    K1np = exp(2.83655-2307.1266./(tempT+273.15)-1.5529413.*log(tempT+273.15)-(0.207608410+4.0484./(tempT+273.15)).*(Sal(1)).^(1/2)+tmpk1np);
    DVk1 = -25.50+0.1271.*tempT;
    kapk1 = -0.00308+tempT.*0.0877.*10^-3;
    dJdt(41) = K1np.*exp(-DVk1.*Press(1)./(R.*(tempT+273.15))+0.5.*((kapk1.*(Press(1)).^2)./(R.*(tempT+273.15)))) - J(41,1);
end

%K2 surface ocean

if t < 1e3;
    dJdt(42) = 0;
else
    tmpk2np = 0.1130822.*Sal(1)-0.00846934.*(Sal(1)).^(3/2)+log(1-0.001005.*Sal(1));
    K2np = exp(-9.226508-3351.6106./(tempT+273.15)-0.2005743.*log(tempT+273.15)-(0.106901773+23.9722./(tempT+273.15)).*(Sal(1)).^(1/2)+tmpk2np);
    DVk2 = -15.82-0.0219.*tempT;
    kapk2 = 0.00113-tempT.*0.1475.*10^-3;
    dJdt(42) = K2np.*exp(-DVk2.*Press(1)./(R.*(tempT+273.15))+0.5.*((kapk2.*(Press(1)).^2)./(R.*(tempT+273.15)))) - J(42,1);
end

%K1-sulfide surface ocean

J(43) = 10^-(-98.080 + 5765.4/(tempT+273.15) + 15.0455*log(tempT+273.15) - 0.157*Sal(1)^(1/2) + 0.0135*Sal(1));
    
%Ksp calcite surface ocean

if t < 1e3;
    dJdt(44) = 0;
else
    tmpkspcnp = (-0.77712+0.0028426.*(tempT+273.15)+178.34./(tempT+273.15)).*(Sal(1)).^(1/2)-0.07711.*Sal(1)+0.0041249.*(Sal(1)).^(1.5);
    KspCnp = 10.^(-171.9065-0.077993.*(tempT+273.15)+2839.319./(tempT+273.15)+71.595.*log10(tempT+273.15)+tmpkspcnp);
    DVkspc = -48.76+0.5304.*tempT;
    kapkspc = -0.01176+tempT.*0.3692.*10^-3;
    dJdt(44) = KspCnp.*exp(-DVkspc.*Press(1)./(R.*(tempT+273.15))+0.5.*((kapkspc.*(Press(1)).^2)./(R.*(tempT+273.15)))) - J(44,1); % - 3.655e-8*(5.14 - J(7)/J(5)) - J(44,1);
end

%Kw H2O surface ocean

J(45) = exp(148.96502 - 13847.26./(tempT+273.15) - 23.6521.*log(tempT+273.15) + (118.67./(tempT+273.15) - 5.977 + 1.0495.*log(tempT+273.15)).*(Sal(1)).^(1/2) - 0.01615.*Sal(1));
    
%Kh deep ocean
J(46) = 0;
%K1 deep ocean

if t < 1e3;
    dJdt(47) = 0;
else
    tmpk1npd = 0.0846834.*Sal(2)-0.00654208.*(Sal(2)).^(3/2)+log(1-0.001005.*Sal(2));
    K1npd = exp(2.83655-2307.1266./((tempT-Tgrad)+273.15)-1.5529413.*log((tempT-Tgrad)+273.15)-(0.207608410+4.0484./((tempT-Tgrad)+273.15)).*(Sal(2)).^(1/2)+tmpk1npd);
    DVk1d = -25.50+0.1271.*(tempT-Tgrad);
    kapk1d = -0.00308+(tempT-Tgrad).*0.0877.*10^-3;
    dJdt(47) = K1npd.*exp(-DVk1d.*Press(2)./(R.*((tempT-Tgrad)+273.15))+0.5.*((kapk1d.*(Press(2)).^2)./(R.*((tempT-Tgrad)+273.15)))) - J(47,1);
end

%K2 deep ocean

if t < 1e3;
    dJdt(48) = 0;
else
    tmpk2npd = 0.1130822.*Sal(2)-0.00846934.*(Sal(2)).^(3/2)+log(1-0.001005.*Sal(2));
    K2npd = exp(-9.226508-3351.6106./((tempT-Tgrad)+273.15)-0.2005743.*log((tempT-Tgrad)+273.15)-(0.106901773+23.9722./((tempT-Tgrad)+273.15)).*(Sal(2)).^(1/2)+tmpk2npd);
    DVk2d = -15.82-0.0219.*(tempT-Tgrad);
    kapk2d = 0.00113-(tempT-Tgrad).*0.1475.*10^-3;
    dJdt(48) = K2npd.*exp(-DVk2d.*Press(2)./(R.*((tempT-Tgrad)+273.15))+0.5.*((kapk2d.*(Press(2)).^2)./(R.*((tempT-Tgrad)+273.15)))) - J(48,1);
end

%K1-sulfide deep ocean

J(49) = 10^-(-98.080 + 5765.4/((tempT-Tgrad)+273.15) + 15.0455*log((tempT-Tgrad)+273.15) - 0.157*Sal(1)^(1/2) + 0.0135*Sal(1));

%Ksp calcite deep ocean

if t < 1e3;
    dJdt(50) = 0;
else
    tmpkspcnpd = (-0.77712+0.0028426.*((tempT-Tgrad)+273.15)+178.34./((tempT-Tgrad)+273.15)).*(Sal(2)).^(1/2)-0.07711.*Sal(2)+0.0041249.*(Sal(2)).^(1.5);
    KspCnpd = 10.^(-171.9065-0.077993.*((tempT-Tgrad)+273.15)+2839.319./((tempT-Tgrad)+273.15)+71.595.*log10((tempT-Tgrad)+273.15)+tmpkspcnpd);
    DVkspcd = -48.76+0.5304.*(tempT-Tgrad);
    kapkspcd = -0.01176+(tempT-Tgrad).*0.3692.*10^-3;
    dJdt(50) = KspCnpd.*exp(-DVkspcd.*Press(2)./(R.*((tempT-Tgrad)+273.15))+0.5.*((kapkspcd.*(Press(2)).^2)./(R.*((tempT-Tgrad)+273.15)))) - J(50,1); % - 3.655e-8*(5.14 - J(7)/J(5)) - J(50,1);
end

%Kw H2O deep ocean

J(51) = exp(148.96502 - 13847.26./((tempT-Tgrad)+273.15) - 23.6521.*log((tempT-Tgrad)+273.15) + (118.67./((tempT-Tgrad)+273.15) - 5.977 + 1.0495.*log((tempT-Tgrad)+273.15)).*(Sal(2)).^(1/2) - 0.01615.*Sal(2));

% -------------------------------------------Volcanic CO2 emissions -------


if t < 2e7;
    dJdt(52) = 0;
elseif t < 2.22e7;
    dJdt(52) = 1.25*J(52)/60e5;
elseif t < 2.75e7
    dJdt(52) = -J(52)*2.05/40e5;
else
    dJdt(52) = 0;
end;


if t < 2.1e7;
    dJdt(53) = 0;
elseif t < 2.75e7
    dJdt(53) = 0; %-J(53)*1/65e5;
else
    dJdt(53) = 0;
end;

% -------------------------------------------Weathering Fluxes-------------


%Mg/Ca and Sr/Ca of weathering fluxe

% 
if t < 2.52e7;    %Carbonate weathering Mg/Ca
    dJdt(80) = 0;
elseif t < 2.75e7
    dJdt(80) = 0; %+J(80)*3.325/40e5;
else
    dJdt(80) = 0;
end;

if t < 2.15e7;    %Carbonate weathering Sr/Ca
    dJdt(81) = 0;
elseif t < 2.75e7
    dJdt(81) = 0;
else
    dJdt(81) = 0;
end;

if t < 2.2e7;    %Silicate weathering Mg/Ca
    dJdt(82) = 0;
elseif t < 2.55e7
    dJdt(82) = 0; %J(82)*0.2/35e5;
else
    dJdt(82) = 0;
end;


if t < 2.4e7;    %Silicate weathering Mg/Ca
    dJdt(83) = 0;
elseif t < 2.75e7
    dJdt(83) = 0; %J(83)*0.2/35e5;
else
    dJdt(83) = 0;
end;

%Ca weathering -------------------------------------------------

if t < 2.0e7;
    dJdt(54) = 0;
elseif t < 2.12e7
    dJdt(54) = -3.5e13/0.12e7; %0; %+J(54)*(1.8*1/150e5);
elseif t < 2.37e7
    dJdt(54) = +7.5e13/0.25e7; %+J(54)*(1.8*1/150e5);
end

J(55) = (1/(1+J(82)+J(83)))*J(39)*exp((tempT-13.0)*0.08);

%Mg weathering -------------------------------------------------

J(56) = J(54)*J(80);

J(57) = J(82)*(1/(1+J(82)+J(83)))*J(39)*exp((tempT-13.0)*0.08);

%Sr weathering -------------------------------------------------

J(58) = J(54)*J(81);

J(59) = J(83)*(1/(1+J(82)+J(83)))*J(39)*exp((tempT-13.0)*0.08);

% Alkalinity carbonate weathering ----------------------------------------

J(60) = 2*(J(54)+J(56)+J(58));

J(61) = 2*(J(55)+J(57)+J(59));

% Hydrothermal fluxes ---------------------------------------------------

J(62) = 1;

J(63) = 1;

J(64) = 10*3e13; %*(J(52)/(3.1*1.8e13));

 if t < 2.60e7;
     J(64) = 10*2.75e13; %*(J(52)/(3.1*1.8e13));
 else t < 2.75e7;
     J(64) = 10*1*2.75e13; %*(J(52)/(3.1*1.8e13));
 end

%dJdt(65) = 0;

%J(65) = 10*6e14*((tempT-10)/60);

 if t < 2.60e7;
     J(65) = 10*29.05e13*(53-(73.45-1.13*(tempT+9)))/1000;
 else t < 2.75e7;
     J(65) = 10*29.05e13*(53-(73.45-1.13*(tempT+9)))/1000;
 end

% ---------------------------Isotopes--------------------------------------

% MG CARBONATE WEATHERING

if t < 2.35e7;
    dJdt(66) = 0;
elseif t < 2.75e7
    dJdt(66) = 0; %-J(66)*(1.8*1/150e5);
end


% MG SILICATE WEATHERING
dJdt(67) = 0;
% MG CLAY PRECIP
dJdt(68) = 0;
% MG CARBONATE PRECIP
dJdt(69) = 0;
% MG DOLOMITE PRECIP
if t < 2.55e7;
    dJdt(70) = 0;
elseif t < 2.60e7;
    dJdt(70) = 0; %+35*4.5*0.4/30e6;
elseif t < 2.68e7
    dJdt(70) = 0;
elseif t < 2.69e7
    dJdt(70) = 0; %+15/10e6;
else
    dJdt(70) = 0;
end;
% CA CARBONATE WEATHERING
dJdt(71) = 0;
% CA SILICATE WEATHERING
dJdt(72) = 0;
% CA HYDROTHERMAL SOURCE
dJdt(73) = 0;
% CA DOLOMITE SOURCE
dJdt(74) = 0;
% CA CARBONATE SINK
dJdt(75) = 0;
% CA DOLOMITE SINK
dJdt(76) = 0;
%SR CARBONATE WEATHERING
if t < 2.1e7;
    dJdt(77) = 0;
elseif t < 2.65e7;
    dJdt(77) = 0;
    else
    dJdt(77) = 0;
end
%SR SILICATE WEATHERING
if t < 2.35e7;
    dJdt(78) = 0;
elseif t < 2.65e7;
    dJdt(78) = 0; %3.95e-3/25e5;
elseif t < 2.75e7;
    dJdt(78) = 0; %0/10e5;
end
%SR HYDROTHERMAL SOURCE
dJdt(79) = 0;

%--------------------------------------------------------MASS BALANCE EQNS

SrCaSW = J(9)/J(5);
MgCaSW = J(7)/J(5);

% ODE's for MALK ----------------------------------------------------------

dJdt(1) = J(60) + J(61) - 2*Precip*(1+J(35)+J(36)*J(9)/J(5)) + Trans(1)*J(2)/V(3) - Trans(1)*J(1)/V(2) + fDISS_so*2*Diss*(1+J(35)+J(36)*J(9)/J(5)) - 4*J(37);
dJdt(2) = Trans(1)*J(1)/V(2) - Trans(1)*J(2)/V(3) + (1-fDISS_so)*2*Diss*(1+J(35)+J(36)*J(9)/J(5)) + 2*(HySrCa*J(62)*J(64)*J(8)/V(3)) - 2*(J(10)*J(62)*J(64)/V(3));

% ODE's for MTCO2 ---------------------------------------------------------

dJdt(3) = J(52) + J(53) + J(54) + J(56) + J(58) - Precip*(1+J(35)+J(36)*J(9)/J(5)) + fDISS_so*Diss*(1+J(35)+J(36)*J(9)/J(5)) + Trans(1)*J(4)/V(3) - Trans(1)*(TCO2s) - 2*J(37) - Corg;
dJdt(4) = -1*Trans(1)*J(4)/V(3) + Trans(1)*(TCO2s) + (1-fDISS_so)*Diss*(1+J(35)+J(36)*J(9)/J(5)) + Corg; 

% ODE's for CA ------------------------------------------------------------

dJdt(5) = J(54) + J(55) + Trans(1)*J(6)/V(3) - Trans(1)*J(5)/V(2) - Precip - J(37) + J(38) + fDISS_so*Diss;
dJdt(6) = J(62)*J(64)*J(8)/V(3) + J(63)*J(65) - Trans(1)*J(6)/V(3) + Trans(1)*J(5)/V(2) + (1-fDISS_so)*Diss;

% ODE's for MG ------------------------------------------------------------

dJdt(7) = J(56) + J(57) + Trans(1)*J(8)/V(3) - Trans(1)*J(7)/V(2) - Precip*J(35) + Diss*fDISS_so*J(35) - J(37) - J(38);
dJdt(8) = -1*J(64)*J(8)/V(3) - J(65) - Trans(1)*J(8)/V(3) + Trans(1)*J(7)/V(2) + Diss*(1-fDISS_so)*J(35);

% ODE's for Sr ------------------------------------------------------------

dJdt(9) = J(58) + J(59) + Trans(1)*J(10)/V(3) - Trans(1)*J(9)/V(2) - Precip*J(36)*(J(9)/J(5)) + Diss*fDISS_so*J(36)*(J(9)/J(5));
% CORRECTED: low-T Sr sink in proportion to the Mg removed, (Sr/Mg)_deep * J(65); was J(10)*J(63)*J(65)/V(3)
dJdt(10) = HySrCa*J(62)*J(64)*J(8)/V(3) + HySrCa*J(63)*J(65) - Trans(1)*J(10)/V(3) + Trans(1)*J(9)/V(2) + Diss*(1-fDISS_so)*J(36)*(J(9)/J(5)) - J(10)*J(62)*J(64)/V(3) - (J(10)/J(8))*J(63)*J(65);

% ODE's for PO4
dJdt(11) = 0;
dJdt(12) = 0;
% ODE's for Corg
dJdt(13) = 0;
dJdt(14) = 0;
% ODE's for O2
dJdt(15) = 0;
dJdt(16) = 0;
% ODJE's for SO4;
dJdt(17) = 0;
dJdt(18) = 0;
% ODE's for H2S;
dJdt(19) = 0;
dJdt(20) = 0;

% --------------------------------------------ISOTOPE MASS BALANCE EQNS----

% ODE's for TCO2 isotopes
dJdt(21) = 0;
dJdt(22) = 0;
% ODE's for Ca isotopes
dJdt(23) =  J(71)*J(54) + J(72)*J(55) + Trans(1)*J(24)/V(3) - Trans(1)*J(23)/V(2) - Precip*(1-J(35)-J(36)*SrCaSW)*(J(23)/J(5) - J(75)) + Diss*fDISS_so*(1-J(35)-J(36)*SrCaSW)*(J(23)/J(5)-J(75)) - J(37)*(J(23)/J(5)-J(76)) + J(38)*J(74);
dJdt(24) =  J(73)*J(62)*J(64)*J(8)/V(3) + J(73)*J(63)*J(65) - Trans(1)*J(24)/V(3) + Trans(1)*J(23)/V(2) + Diss*(1-fDISS_so)*(1-J(35)-J(36)*SrCaSW)*(J(23)/J(5)-J(75));
% ODE's for Mg isotopes
dJdt(25) =  Trans(1)*J(26)/V(3) - Trans(1)*J(25)/V(2) + J(66)*J(56) + J(67)*J(57) - Precip*J(35)*(J(25)/J(7)-J(69)) + Diss*fDISS_so*J(35)*(J(25)/J(7)-J(69)) - J(37)*(J(25)/J(7)-J(70)) - J(38)*(J(25)/J(7)-J(70));
% CORRECTED: J(65) is a Mg flux here (SI Eq. S8d), so the clay isotope sink is (d_deep - eps)*J(65); was *J(65)*J(8)/V(3)
dJdt(26) = Trans(1)*J(25)/V(2) - Trans(1)*J(26)/V(3) - (J(26)/J(8)-J(68))*J(65) - (J(26)/J(8))*J(64)*J(8)/V(3) + Diss*(1-fDISS_so)*J(35)*(J(25)/J(7)-J(69));
% ODE's for Sr isotopes
dJdt(27) = Trans(1)*J(28)/V(3) - Trans(1)*J(27)/V(2) - Precip*J(36)*SrCaSW*(J(27)/J(9)) + J(58)*(1/(1+1/((1/Sr8886)*J(77))+1/J(77))) + J(59)*(1/(1+1/((1/Sr8886)*J(78))+1/J(78))) + Diss*fDISS_so*J(36)*SrCaSW*(J(27)/J(9));
tempHySrSO = HySrCa*(1/(1+1/((1/Sr8886)*J(79))+1/J(79)))*J(62)*J(64)*J(8)/V(3) + HySrCa*(1/(1+1/((1/Sr8886)*J(79))+1/J(79)))*J(63)*J(65); % CORRECTED: was *J(63)*J(65)*J(8)/V(3)
tempHySrSI = J(62)*J(64)*J(28)/V(3) + (J(28)/J(8))*J(63)*J(65); % CORRECTED: was J(63)*J(65)*J(28)/V(3)
dJdt(28) = -1*Trans(1)*J(28)/V(3) + Trans(1)*J(27)/V(2) + tempHySrSO - tempHySrSI + Diss*(1-fDISS_so)*J(36)*SrCaSW*J(27)/J(9);   
% ODE's for SO4 isotopes
dJdt(29) = 0;
dJdt(30) = 0;
