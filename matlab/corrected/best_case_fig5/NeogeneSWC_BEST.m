% CORRECTED copy (2026). Changes are marked 'CORRECTED'; see README.md. Unmodified original in matlab/original/
% Box model for ALK,TCO2,Ca,Mg

clear all;
clc; 
%clf(figure(1)); clf(figure(2)); clf(figure(3)); clf(figure(5)); clf(figure(4)); clf(figure(6)); clf(figure(7)); clf(figure(8));
load cenod26.mat
%%
age = cenod26(:,1);

d26Mg = cenod26(:,2) + 3.85; 
d26MgF = cenod26(:,8) + 3.85; 
Sr_t = cenod26(:,3);
Srisotope = cenod26(:,4); 
FI_t = cenod26(:,5);
FI_Mg = cenod26(:,6);
F_time = cenod26(:,9);

global V K Trans Aoc Temp Press Sal Weath Outgas Carb Hydro isorat Isotope SST W_const HySrCa Tgrad WsMGCA WcMGCA WsSRCA WcSRCA fDISS_so Sr8886

time = 2.75e7;   % duration of integration, in 10 yr timesteps. so 1e7 is 100 million yrs.  

Aoc = 361e12;                               % surface area of the ocean (m2)
Doc = 3800;                                 % average depth of the ocean (m)
Voc = Aoc*Doc*100^3/1000;                   % volume of the ocean (L)

Vatm = 1.773e20;                            % Volume of the atmosphere (mol);

zs = 100;                                   % depth of surface box 
zd = 3500;                                  % mean depth of the deep ocean

Press = [zs/10, zd/10];                     % Pressure (bar)

Vs = Aoc*zs*100^3/1000;                     % Volume of the surface box (kg)
Vd = Voc - Vs;                              % Volume of the deep box (kg)

V = [Vatm', Vs', Vd'];                      % Volume Vector

%Temperature and Salinity

Ts_i = 20;                                  % Initial Temperature SO (C)
Tgrad = 13;                                 % Initial AVG SO-DO DT (C)
Td_i = Ts_i - Tgrad;                        % Calculated DO Temp (C)

Temp_i = [Ts_i, Td_i];

Ss = 35;
Sd = 35;

Sal = [Ss,Sd];

%Equilibrium Constants

[Kh, K1, K2, K1s, KspC, Kw] = KcarbMg(Temp_i, Sal, Press);

Ks = [Kh(1) K1(1) K2(1) K1s(1) KspC(1) Kw(1)];
Kd = [Kh(2) K1(2) K2(2) K1s(2) KspC(2) Kw(2)];

%------  Initial Conditions ----------------------------------

MALKinit = 2.0e-3*Voc;       % Initial alkalinity in ocean (eq/L)
MTCO2init = 2.4e-3*Voc;      % Initial Total CO2 (ocean + atm);

MCAinit  = 28.3e-3*Voc;         % Initial Total Ca (M);
MMGinit = 35.1e-3*Voc;          % Initial Total Mg (M);
MSRinit = 500e-6*Voc;

MPO4init = 0;
MCORGinit = 0;
MO2init = 0;
MSO4init = 0;
MH2Sinit =0;

dTCO2init = 0;
dCAinit = 0;
dMGinit = -0.6;
dSRinit =  0.708;
dSO4init = 0;

CA4440 = 2.086/96.941;

MG2624 = 11.11/78.99;

MG2524 = 10/78.99;

Sr8886 = 0.8258/0.0986;

isorat = [CA4440 MG2624 MG2524 Sr8886];

pCO2init = 1e-6*Vatm;  %Initial CO2 in atmosphere

% Boxes 1 = surface ocean + atmosphere; Box 2: deep ocean

MCA = zeros(2,1);
MMG = zeros(2,1);
MSR = zeros(2,1);
MTCO2 = zeros(2,1);
MALK = zeros(2,1);

MPO4 = zeros(2,1);
MCORG = zeros(2,1);
MO2 = zeros(2,1);
MSO4 = zeros(2,1);
MH2S = zeros(2,1);

MdTCO2 = zeros(2,1);
MdCA = zeros(2,1);
MdMG = zeros(2,1);
MdSR = zeros(2,1);
MdSO4 = zeros(2,1);

MTCO2(1,1) = pCO2init + MTCO2init*V(2)/Voc;
MTCO2(2,1) = MTCO2init*V(3)/Voc;

MALK(1,1) = MALKinit*V(2)/Voc;
MALK(2,1) = MALKinit*V(3)/Voc;

MCA(1,1) = MCAinit*V(2)/Voc;
MCA(2,1) = MCAinit*V(3)/Voc;

MMG(1,1) = MMGinit*V(2)/Voc;
MMG(2,1) = MMGinit*V(3)/Voc;

MSR(1,1) = MSRinit*V(2)/Voc;
MSR(2,1) = MSRinit*V(3)/Voc;

MPO4(1,1) = MPO4init*V(2)/Voc;
MPO4(2,1) = MPO4init*V(3)/Voc;

MCORG(1,1) = MCORGinit*V(2)/Voc;
MCORG(2,1) = MCORGinit*V(3)/Voc;

MO2(1,1) = MO2init*V(2)/Voc;
MO2(2,1) = MO2init*V(3)/Voc;

MSO4(1,1) = MSO4init*V(2)/Voc;
MSO4(2,1) = MSO4init*V(3)/Voc;

MH2S(1,1) = MH2Sinit*V(2)/Voc;
MH2S(2,1) = MH2Sinit*V(3)/Voc;

MdTCO2(1,1) = MTCO2init*dTCO2init*V(2)/Voc;
MdTCO2(2,1) = MTCO2init*dTCO2init*V(3)/Voc;

MdCA(1,1) = MCAinit*dCAinit*V(2)/Voc;
MdCA(2,1) = MCAinit*dCAinit*V(3)/Voc;

MdMG(1,1) = MMGinit*dMGinit*V(2)/Voc;
MdMG(2,1) = MMGinit*dMGinit*V(3)/Voc;

MdSR(1,1) = MSRinit*(1/(1+1/(dSRinit*(1/Sr8886))+1/dSRinit))*V(2)/Voc;
MdSR(2,1) = MSRinit*(1/(1+1/(dSRinit*(1/Sr8886))+1/dSRinit))*V(3)/Voc;

MdSO4(1,1) = MSO4init*dSO4init*V(2)/Voc;
MdSO4(2,1) = MSO4init*dSO4init*V(3)/Voc;

MASS = [MALK; MTCO2; MCA; MMG; MSR; MPO4; MCORG; MO2; MSO4; MH2S; MdTCO2; MdCA; MdMG; MdSR; MdSO4];

%------  Fluxes and piston velocities ------------------------

U = 0.4*V(2);            % Mixing parameter for surface/deep ocean as a fraction of the volume of the surface ocean (0.4 = 40% per 10 yrs)

Trans = (U);


%  WEATHERING FLUXES %

% ------ carbonate weathering --------------------------------

WcCA = 7.5e12*10; %8e12*10;                       % Weathering rate of Ca from carbonates (mol/yr)
WcMGCA = 0.19;                           % Mg/Ca ratio of carbonate being weathered (0.03 = low Mg calcite; 1 = dolomite)
WcSRCA = 0.12*10e-3;                     % Sr/Ca ratio of carbonate being weathered 
WcMG = WcMGCA*WcCA;                      % Weathering rate of Mg from carbonates
WcSR = WcSRCA*WcCA;                      % Weathering rate of Sr from carbonates

WcC = WcCA + WcMG + WcSR;                       % Weathering rate of C from carbonates
WcALK = 2*(WcCA + WcMG + WcSR);                 % Weathering rate of ALK from carbonates

% ------ silicate weathering ---------------------------------

WsCA = 2e12*10;                        % Weathering rate of Ca from silicates 15 x 1012 (mol/yr) 
WsMGCA = 1;                         % Ratio of Mg/Ca in silicates being weathered (primary silicates - secondary silicates (clays))
WsSRCA = 2.2e-3;                         % Ratio of Sr/Ca in silicates being weathered (primary silicates - secondary silicates)
                                           
WsMG = WsMGCA*WsCA;                    % Weathering rate of Mg from silicates
WsSR = WsSRCA*WsCA;                    % Weathering rate of Sr from silicates

WsKCA = 0.0;                            % Ratio of K/Ca in silicates being weathered
WsNACA = 0.0;                           % Ratio of Na/Ca in silicates being weathered

WsK = WsKCA*WsCA;                        % Weathering rate of K from silicates
WsNA = WsNACA*WsCA;                      % Weathering rate of Na from silicates

WSO4 = 0;                             % Rate of SO42- production over the continents: S oxidation is an alkalinity sink (produces cations w/o alkalinity)
WFe = 0;                              % Rate of Fe oxidation to Fe-oxides --> protons released consume alkalinty (produce cations w/o alkalinity)

W_const = [WcMGCA WsMGCA WcSRCA WsSRCA];

WsALK = 2*WsCA + 2*WsMG + 2*WsSR + WsK + WsNA - 2*WSO4 - WFe;   % Net release of alkalinty from silicate weathering is equal to the net cations released minus the contribution of S and Fe oxidation

Weath = [WcCA WsCA WcMG WsMG WcSR WsSR WcALK WsALK];

WeathRatios = [WcMGCA WcSRCA WsMGCA WsSRCA];


% ------ Carbonate Precipitation/Dissolution --------

kp =11e12;             %  global rate constant for carbonate precipitation (mol CaCO3/ 10 yr)
kps = 1e10;            %  global rate constant for sedimentary carbonate precipitation (mol CaCO3/ 10 yr)
kd = 400*kp;            %  global rate constant for carbonate dissolution (mol CaCO3/ 10 yr)

DOm = 0.89;            %  Average gradient in carbonate saturation between site of precipitation and burial (ala Higgins et al., 2009)

XMg = 0.03;          %  Fraction of Mg in global carbonate sink.
XSr = 0.15;

Ndol = 0;              % mol Mg precipitated as dolomite. (Mg, Ca, and DIC from seawater)

Xdol = 0.85e12*10;        % mol Mg precipitated as dolomite (Mg removed from SW, Ca added to SW, no change in DIC).

fDISS_so = 0.25;

Dol = [Ndol Xdol];

Carb = [kp kps kd DOm XMg XSr];

% ------ Hydrothermal Fluxes ------------------------

HySrCa = .0011;   % ratio of Sr to Ca due to hydrothermal alteration of oceanic crust.

HyLowCA = 1;      % ratio of Ca/Mg in low temperature alteration
HyHighCA = 1;     % ratio of Ca/Mg in high temperature alteration of oceanic crust; also affected by Na,K uptake and SO4 (anhydrite)

HyHighMG = 3e13*10; %2.0*5e13*10;
HyLowMG = 1e16*10; %0.5e12*10;

Hydro = [HyLowCA HyHighCA HyHighMG HyLowMG];

% ------ Volcanic Fluxes ----------------------------

Vmorb = 2.5e13;   % Volcanic flux from MORB volcanism (mol C/yr)
Varc = 4e13;    % Volanic flux from arc volcanism (mol C/yr)

Outgas = [Vmorb Varc];

tempT = 20; 

% ------ Isotopes -----------------------------------

d26carbW = -2.20;
d26silW = -0.3;

ep26clay = -0.7;   % CORRECTED: alpha = 1.0007 as in text/Table 1 (archived value was -0.5; see README correction 7)
ep26carb = 2;
ep26dol = 2;

d44carbW = 0;
d44silW = 0;
d44hydro = 0;
d44dol = 0;

ep44carb = 1.1;
ep44dol = 0;

d8786carbW = 0.70755;
d8786silW = 0.710;
d8786hydro = 0.7027;

Isotope = [d26carbW d26silW ep26clay ep26carb ep26dol d44carbW d44silW d44hydro d44dol ep44carb ep44dol d8786carbW d8786silW d8786hydro];

% Mg/Ca and Sr/Ca of silicate and carbonate weathering

%WcMGCA = 0.2;                           % Mg/Ca ratio of carbonate being weathered (0.03 = low Mg calcite; 1 = dolomite)
%WcSRCA = 0.15*10e-3;                     % Sr/Ca ratio of carbonate being weathered 
%WcMG = WcMGCA*WcCA;                      % Weathering rate of Mg from carbonates
%WcSR = WcSRCA*WcCA;                      % Weathering rate of Sr from carbonates

%WcC = WcCA + WcMG + WcSR;                       % Weathering rate of C from carbonates
%WcALK = 2*(WcCA + WcMG + WcSR);                 % Weathering rate of ALK from carbonates

% ------ silicate weathering ---------------------------------

%WsCA = 2e12*10;                        % Weathering rate of Ca from silicates 15 x 1012 (mol/yr) 
%WsMGCA = 0.72;                         % Ratio of Mg/Ca in silicates being weathered (primary silicates - secondary silicates (clays))
%WsSRCA = 2.2e-3;                         % Ratio of Sr/Ca in silicates being weathered (primary silicates - secondary silicates)

%----------------------------------------temperature & silicate weathering

Ksil_i = 48e12;

Ksil = (Ksil_i);

%-------------------------------------------

J = [MASS; Carb'; Dol'; Ksil; Ks'; Kd'; Outgas'; Weath'; Hydro'; Isotope'; WeathRatios'; tempT];      % This is one long vector and will become a matrix in time.

Jt0 = J(:,1);
%%
% Variables calculated from mass and charge balance equations

% V = [Vatm', Vs', Vd'];
% Temp = [Ts, Td];
% Sal = [Ss,Sd];
% Ks = [Kh(1) K1(1) K2(1) K1s(1) KspC(1) Kw(1)];
% Kd = [Kh(2) K1(2) K2(2) K1s(2) KspC(2) Kw(2)];
% Trans = [U Gxs];
% Carb = [kp np kd nd DOm XMg XSR];
% Hydro = [HlCA(45) HhCA(46) HlMG(47) HhMg(48)];
% Weath = [WcCA(20) WsCA(21) WcMG(22) WsMG(23) WcSR(24) WsSR(25) WcALK(26) WsALK(27)];
% Isotope = [d26carbW(30) d26silW(31) ep26clay(32) ep26carb(33) ep26dol(34) d44carbW(35) d44silW(36) d44hydro(37) d44dol(38) ep44carb(39) ep44dol(40) d8786carbW(41) d8786silW(42) d8786hydro(43) d8786carbP(44)];
% isorat = [CA4440 MG2624 MG2524 Sr8786sw_i Sr8886];

% Integrate ODE's



    tspan = (0:1e5:time);
    
    options = odeset('RelTol',1e-8,'AbsTol',1e-6);   % CORRECTED: was 1e-35 and not passed to ode15s

[t,J]=ode15s('dMdt',tspan,Jt0,options);   % CORRECTED: options now passed



% tempT = 4*log(pCO2s/280e-6)+13.5;

%--------------------------------------------------------------------------
%%
Vbl = [23,length(t)];             % Vbl = 1-2: H     9-10: HCO3     17: Ca ocean (mM)           21: Sr ocean (um)
                                  %       3-4: pH    11-12: CO3     18: Mg ocean (mM)           22: 87Sr/86Sr ocean
Jprime = J';                      %       5-6: ALK   13-14: TCO2    19: d44Ca surface ocean
                                  %       7-8: CO2   15-16: Omega   20: d26Mg surface ocean 
%%                                                            

Khs = zeros(1,length(t));
K1s = zeros(1,length(t));
K2s = zeros(1,length(t));
KspCs = zeros(1,length(t));
K1d = zeros(1,length(t));
K2d = zeros(1,length(t));
KspCd = zeros(1,length(t));
Hs = zeros(1,length(t));
pHs = zeros(1,length(t));
CO3s = zeros(1,length(t));
pCO2s = zeros(1,length(t));
HCO3s = zeros(1,length(t));
CO2s = zeros(1,length(t));
TCO2s = zeros(1,length(t));
Hd = zeros(1,length(t));
pHd = zeros(1,length(t));
CO2d = zeros(1,length(t));
HCO3d = zeros(1,length(t));
CO3d = zeros(1,length(t));
TCO2d = zeros(1,length(t));
tempT = zeros(1,length(t));
Ksilic = zeros(1,length(t));
Ca_sil = zeros(1,length(t));
Mg_sil = zeros(1,length(t));
Sr_sil = zeros(1,length(t));
sil_W = zeros(1,length(t));
carb_W = zeros(1,length(t));
Precip = zeros(1,length(t));           
Diss = zeros(1,length(t));
ALKPrecip = zeros(1,length(t));
V_CO2 = zeros(1,length(t));
f_arc = zeros(1,length(t));
SrCaSW = zeros(1,length(t));
MgCaSW = zeros(1,length(t));
Mg = zeros(1,length(t));
Ca = zeros(1,length(t));
Sr = zeros(1,length(t));
MgCa = zeros(1,length(t));
Ca_W = zeros(1,length(t));
Mg_W = zeros(1,length(t));
Sr_W = zeros(1,length(t));
del_Carb = zeros(1,length(t));
MgCa_W = zeros(1,length(t));
fs_Ca_W = zeros(1,length(t));
fs_Mg_W = zeros(1,length(t));
fs_Sr_W = zeros(1,length(t));
Ca_Hy = zeros(1,length(t));
fl_Ca_Hy = zeros(1,length(t));
Mg_Hy = zeros(1,length(t));
fl_Mg_Hy = zeros(1,length(t));
Sr_Hy = zeros(1,length(t));
Ca_Carb = zeros(1,length(t));
Mg_Carb = zeros(1,length(t));
Sr_Carb = zeros(1,length(t));
Ca_dol = zeros(1,length(t));
Mg_dol = zeros(1,length(t));
MgCa_Carb = zeros(1,length(t));
Ca_bal = zeros(1,length(t));
dCaW = zeros(1,length(t));
dMgW = zeros(1,length(t));
dSrW = zeros(1,length(t));
dSrSW = zeros(1,length(t));
ALKbal = zeros(1,length(t));
Cbal = zeros(1,length(t));
%--------------------------------------
OMs = zeros(1,length(t));
OMd = zeros(1,length(t));
delOM = zeros(1,length(t));
OmegaB = zeros(1,length(t));
ALKsd = zeros(1,length(t));
TCO2sd = zeros(1,length(t));
Mg_LHy = zeros(1,length(t));
Mg_totHy = zeros(1,length(t));

for z = 1:length(t);

% -------------------------------------------Carbonate Equilibria Constants

Tgrad = 10;  % temperature gradient in the ocean

R = 83.131;  % gas constant

%Kh surface ocean

Khs(z) = Jprime(40,z); %exp(9345.17./(tempT(z)+273.15)-60.2409+23.3585.*log((tempT(z)+273.15)./100)+Sal(1).*(0.023517-0.00023656.*(tempT(z)+273.15)+0.0047036.*((tempT(z)+273.15)./100).^2));
 
%K1 surface ocean

K1s(z) = Jprime(41,z); %K1so(z); %*0.155*((Jprime(7,z)/V(2)-52e-3)/52e-3) + .03*((Jprime(5,z)/V(2)-10e-3)/10e-3)*K1so(z) + K1so(z);

%K2 surface ocean

K2s(z) = Jprime(42,z); %K2so(z); %*0.442*((Jprime(7,z)/V(2)-52e-3)/52e-3) + .038*((Jprime(5,z)/V(2)-10e-3)/10e-3)*K2so(z) + K2so(z);

%Ksp calcite surface ocean

KspCs(z) = Jprime(44,z); %KspCnp.*exp(-DVkspc.*Press(1)./(R.*(tempT(z)+273.15))+0.5.*((kapkspc.*(Press(1)).^2)./(R.*(tempT(z)+273.15)))) - 3.655e-8*(5.14 - Jprime(7,z)/Jprime(5,z));

%K1 deep ocean

K1d(z) = Jprime(47,z); %K1do(z); %*0.155*((Jprime(7,z)/V(2)-52e-3)/52e-3) + .03*((Jprime(5,z)/V(2)-10e-3)/10e-3)*K1do(z) + K1do(z);

%K2 deep ocean

K2d(z) = Jprime(48,z); %K2do(z); %*0.442*((Jprime(7,z)/V(2)-52e-3)/52e-3) + .038*((Jprime(5,z)/V(2)-10e-3)/10e-3)*K2do(z) + K2do(z);

%Ksp calcite deep ocean

KspCd(z) = Jprime(50,z); %KspCnpd.*exp(-DVkspcd.*Press(2)./(R.*((tempT(z)-Tgrad)+273.15))+0.5.*((kapkspcd.*(Press(2)).^2)./(R.*((tempT(z)-Tgrad)+273.15)))) - 3.655e-8*(5.14 - Jprime(7,z)/Jprime(5,z));
    
% Calculate H+ and CO3 in the surface box

A = Jprime(1,z) + Jprime(1,z)*(V(1)/(Khs(z)*V(2))); 
B = Jprime(1,z)*K1s(z) - Jprime(3,z)*K1s(z); 
C = Jprime(1,z)*K1s(z)*K2s(z) - 2*Jprime(3,z)*K1s(z)*K2s(z); 

Hs(z) = (-B + sqrt(B^2-4*A*C))/(2*A);
pHs(z) = -log10(Hs(z));

CO3s(z) = (K1s(z)*K2s(z)/(Hs(z)^2))*Jprime(3,z)/(V(1)/Khs(z) + V(2) + V(2)*K1s(z)/Hs(z) + V(2)*K1s(z)*K2s(z)/Hs(z)^2);
pCO2s(z) = CO3s(z)*Hs(z)^2/(Khs(z)*K1s(z)*K2s(z));
HCO3s(z) = CO3s(z)*Hs(z)/K2s(z);
CO2s(z) = HCO3s(z)*Hs(z)/K1s(z);

TCO2s(z) = CO2s(z) + HCO3s(z) + CO3s(z);

% Calculate H+ and CO3 in the deep box

A1 = Jprime(2,z); 
B1 = Jprime(2,z)*K1d(z) - Jprime(4,z)*K1d(z); 
C1 = Jprime(2,z)*K1d(z)*K2d(z) - 2*Jprime(4,z)*K1d(z)*K2d(z); 

Hd(z) = (-B1 + sqrt(B1^2-4*A1*C1))/(2*A1);
pHd(z) = -log10(Hd(z));

CO2d(z) = (Jprime(4,z)/V(3))/(1+K1d(z)/Hd(z)+K1d(z)*K2d(z)/Hd(z)^2);
HCO3d(z) = CO2d(z)*K1d(z)/Hd(z);
CO3d(z) = HCO3d(z)*K2d(z)/Hd(z);

TCO2d(z) = CO3d(z) + HCO3d(z) + CO2d(z);

% Calculate surface temperature from pCO2;

tempT(z) = 5*log(pCO2s(z)/280e-6)+12;

Ksilic(z) = Jprime(39,z);

Ca_sil(z) = (1/(1+Jprime(82,z)+Jprime(83,z)))*Jprime(39,z)*exp((tempT(z)-13.0)*0.08);
Mg_sil(z) = Jprime(82,z)*(1/(1+Jprime(82,z)+Jprime(83,z)))*Jprime(39,z)*exp((tempT(z)-13.0)*0.08);
Sr_sil(z) = Jprime(83,z)*(1/(1+Jprime(82,z)+Jprime(83,z)))*Jprime(39,z)*exp((tempT(z)-13.0)*0.08);

sil_W(z) = Ca_sil(z) + Mg_sil(z) + Sr_sil(z);
carb_W(z) = Jprime(54,z)+ Jprime(54,z)*Jprime(80,z) + Jprime(54,z)*Jprime(81,z);


% -------------

Precip(z) = 10*0.5*Jprime(31,z)*((Jprime(5,z)/V(2))*CO3s(z)/KspCs(z)-1)^2;                % in mol C
Diss(z) = 10*0.5*Jprime(33,z)*(1-((Jprime(6,z)/V(3))*CO3d(z)/Jprime(50,z)))^2;

ALKPrecip(z) = 2*Precip(z);

V_CO2(z) = Jprime(52,z)+Jprime(53,z);
f_arc(z) = 100*Jprime(53,z)/V_CO2(z);

%--------------------------------------

SrCaSW(z) = Jprime(9,z)/Jprime(5,z);
MgCaSW(z) = Jprime(7,z)/Jprime(5,z);

Mg(z) = Jprime(7,z)/V(2);
Ca(z) = Jprime(5,z)/V(2);
Sr(z) = Jprime(9,z)/V(2);

MgCa(z) = Mg(z)/Ca(z);

Ca_W(z) = Jprime(54,z) + Ca_sil(z);
Mg_W(z) = Jprime(54,z)*Jprime(80,z) + Mg_sil(z);
Sr_W(z) = Jprime(54,z)*Jprime(81,z) + Sr_sil(z);

Carb_W(z) = Jprime(54,z)*(1+Jprime(80,z));

del_Carb(z) = Jprime(54,z)/Jprime(54,1);

MgCa_W(z) = Mg_W(z)/Ca_W(z);

fs_Ca_W(z) = 100*Ca_sil(z)/Ca_W(z);
fs_Mg_W(z) = 100*Mg_sil(z)/Mg_W(z);
fs_Sr_W(z) = 100*Sr_sil(z)/Sr_W(z);

Ca_Hy(z) = Jprime(62,z)*(Jprime(52,z)/(3.1*1.8e13))*Jprime(8,z)/V(3) + Jprime(63,z)*Jprime(65,z)*Jprime(8,z)/V(3);
fl_Ca_Hy(z) = 100*(Jprime(62,z)*(Jprime(52,z)/(3.1*1.8e13))*Jprime(8,z)/V(3)/Ca_Hy(z));

if z < 265
    Mg_Hy(z) = 10*2.75e13*Jprime(8,z)/V(3);   % CORRECTED: model uses 2.75e13 (was 3e13 here) %*(Jprime(52,z)/(3.1*1.8e13)) + Jprime(65,z)*Jprime(8,z)/V(3);
    Mg_LHy(z) = 10*29.05e13*(53-(73.45-1.13*(tempT(z)+9)))/1000;
    Mg_totHy(z) = Mg_Hy(z) + Mg_LHy(z);
else
    Mg_Hy(z) = 10*1*2.75e13*Jprime(8,z)/V(3);   % CORRECTED: model uses 2.75e13 (was 3e13 here) %*(Jprime(52,z)/(3.1*1.8e13)) + Jprime(65,z)*Jprime(8,z)/V(3);
    Mg_LHy(z) = 10*29.05e13*(53-(73.45-1.13*(tempT(z)+9)))/1000;
    Mg_totHy(z) = Mg_Hy(z) + Mg_LHy(z);
end

Sr_Hy(z) = HySrCa*Ca_Hy(z);

Ca_Carb(z) = Precip(z) - Diss(z);
Mg_Carb(z) = Precip(z)*Jprime(35,z) - Diss(z)*fDISS_so*Jprime(35,z) - Diss(z)*(1-fDISS_so)*Jprime(35,z);
Sr_Carb(z) = Precip(z)*Jprime(36,z)*SrCaSW(z) - Diss(z)*Jprime(36,z)*Jprime(9,z)/Jprime(5,z);

Ca_dol(z) = - Jprime(38,z) + Jprime(37,z);
Mg_dol(z) = Jprime(38,z) + Jprime(37,z);

MgCa_Carb(z) = (Mg_Carb(z)+Mg_dol(z))/(Ca_Carb(z)+Mg_Carb(z)+Ca_dol(z));

Ca_bal(z) = Ca_W(z) + Ca_Hy(z) - Ca_Carb(z);

dCaW(z) = (Jprime(71,z)*Jprime(54,z) + Jprime(72,z)*Ca_sil(z))/(Jprime(54,z)+Ca_sil(z));
dMgW(z) = (Jprime(66,z)*Jprime(54,z)*Jprime(80,z) + Jprime(67,z)*Mg_sil(z))/(Jprime(54,z)*Jprime(80,z)+Mg_sil(z));
dSrW(z) = (Jprime(77,z)*Jprime(54,z)*Jprime(81,z) + Jprime(78,z)*Sr_sil(z))/(Jprime(54,z)*Jprime(81,z)+Sr_sil(z));

dSrSW(z) = (Jprime(27,z)/Jprime(9,z))*(1+Sr8886)/(1-(Jprime(27,z)/Jprime(9,z)));

ALKbal(z) = 2*(Ca_W(z) + Mg_W(z) + Sr_W(z)) - ALKPrecip(z)*(1+Jprime(35,z)+Jprime(36,z)*Jprime(9,z)/Jprime(5,z)) + 2*Diss(z)*(1+Jprime(35,z)+Jprime(36,z)*Jprime(9,z)/Jprime(5,z)) + 2*Sr_Hy(z) - 2*Jprime(10,z)*Jprime(62,z)*10*12e13*(Jprime(52,z)/(3.1*1.8e13))/V(3);
Cbal(z) = carb_W(z) + Jprime(52,z) + Jprime(53,z) - Precip(z)*(1+Jprime(35,z)+Jprime(36,z)*Jprime(9,z)/Jprime(5,z)) + Diss(z)*(1+Jprime(35,z)+Jprime(36,z)*Jprime(9,z)/Jprime(5,z));

%--------------------------------------
OMs(z) = (Jprime(5,z)/V(2))*CO3s(z)/KspCs(z);
OMd(z) = (Jprime(6,z)/V(3))*CO3d(z)/KspCd(z);
delOM(z) = 100*(CO3s(z)-CO3d(z))/CO3s(z);
OmegaB(z) = OMs(z)*(1-Jprime(34,z));
ALKsd(z) = Jprime(1,z)/V(2) - Jprime(2,z)/V(3);
TCO2sd(z) = TCO2s(z)-TCO2d(z);


end
%%
% figure(1)
% %subplot(5,1,1)
% plot(t*10/1e3,pCO2s*1e6,'Linewidth',2);
% hold on;
% title('pCO2 vs. Time (yr)');
% ylabel('pCO2 (ppm)');
% xlabel('Time (yrs)');
% xlim([2e5 2.75e5]);
% 
% subplot(5,1,2)
% plot(t*10/1e3,tempT,'Linewidth',2);
% hold on;
% title('Temperature vs. Time (yr)');
% ylabel('Temp (C)');
% xlabel('Time (yrs)');
% xlim([2e5 2.75e5]);
% 
% subplot(5,1,3)
% plot(t*10/1e3,TCO2d*1e3,'g','Linewidth',2); 
% hold on;
% plot(t*10/1e3,TCO2s*1e3,'c','Linewidth',2);
% plot(t*10/1e3,J(:,2)*1e3/V(3),'o','Linewidth',2);
% plot(t*10/1e3,J(:,1)*1e3/V(2),'r','Linewidth',2);
% %h = [TCO2d TCO2s J(:,2) J(:,1)];
% legend('DIC-DO','DIC-SO','ALK-DO','ALK-SO');
% 
% title('ALK(black) and DIC(green) vs Time (yr)');
% ylabel('mEq/mmol');
% xlabel('Time (yrs)');
% xlim([2e5 2.75e5]);
% 
% subplot(5,1,4)
% plot(t*10/1e3,OMs,'Linewidth',2);
% hold on
% plot(t*10/1e3,OMd,'g','Linewidth',2);
% %plot(t,J(:,9)*1e3/V(4),'k','Linewidth',2);
% %plot(t,J(:,10)*1e3/V(5),'r','Linewidth',2);
% ylabel('Omega SO/DO');
% xlabel('Time (yrs)');
% ylim([0 10])
% %title('pH vs Time (yr)');
% xlim([2e5 2.75e5]);
% 
% 
% subplot(5,1,5)
% plot(t*10/1e3,pHs,'Linewidth',2);
% hold on;
% plot(t*10/1e3,pHd,'g','Linewidth',2);
% %plot(t,J(:,9)*1e3/V(4),'k','Linewidth',2);
% %plot(t,J(:,10)*1e3/V(5),'r','Linewidth',2);
% ylabel('pH');
% xlabel('Time (yrs)');
% title('pH vs Time (yr)');
% xlim([2e5 2.75e5]);
% 
% 
% print -dpdf;
%%
figure(8)
%subplot(2,1,1)
% plot(t*10/1e3,1000*Mg,'Linewidth',2);
% hold on;
% plot(2.75e5-FI_t*1e3,FI_Mg,'o','Linewidth',4);
% plot(t*10/1e3,1000*Ca,'r','Linewidth',2);
% title('Mg(blue) and Ca(red) vs. Time (yr)');
% ylabel('mM');
% xlabel('Time (yrs)');
% %ylim([0 500]);
% xlim([2e5 2.75e5]);
% 
% subplot(2,1,2)
plot(t*10/1e3,Jprime(25,:)./Jprime(7,:),'k','Linewidth',2);
hold on;
plot((75-age).*1e3+2e5,d26Mg,'o');
ylim([-3 1]);
ylabel('d26Mg (per mil)');
xlabel('Time (yrs)');
title('d26Mg-seawater vs Time (yr)');
xlim([2e5 2.75e5]);

print -dpdf;
%%
figure(2)
subplot(4,1,1)
plot(t*10/1e3,1000*Mg,'Linewidth',2);
hold on;
plot(2.75e5-FI_t*1e3,FI_Mg,'o','Linewidth',4);
plot(t*10/1e3,1000*Ca,'r','Linewidth',2);
title('Mg(blue) and Ca(red) vs. Time (yr)');
ylabel('mM');
xlabel('Time (yrs)');
%ylim([0 500]);
xlim([2e5 2.75e5]);

subplot(4,1,2)
plot(t*10/1e3,MgCa,'Linewidth',2);
hold on;
%plot(t*10/1e3,1000*Vbl(20,:),'Linewidth',2);
title('Mg/Ca vs. Time (yr)');
ylabel('Mg/Ca (mol/mol)');
xlabel('Time (yrs)');
xlim([2e5 2.75e5]);

subplot(4,1,3)
plot(t*10/1e3,Sr*1e6,'Linewidth',2);
hold on;
title('Sr vs. Time (yr)');
ylabel('uM');
xlabel('Time (yrs)');
xlim([2e5 2.75e5]);

subplot(4,1,4)
plot(t*10/1e3,Sr*1e3./Ca,'Linewidth',2);
hold on;
%plot(t*10/1e3,1000*Vbl(20,:),'Linewidth',2);
title('Sr/Ca vs. Time (yr)');
ylabel('Sr/Ca (1000mol/mol)');
xlabel('Time (yrs)');
xlim([2e5 2.75e5]);


print -dpdf;
%%
figure(3)

% subplot(4,1,1)
% %plot(t*10/1e3,Carb_W/1e12/10,'g','Linewidth',2);
% hold on;
% plot(t*10/1e3,(Mg_W-Mg_sil)/1e12/10,'k','Linewidth',2);
% xlabel('Time (yrs)');
% ylabel('10^1^2 mol/yr');
% title('Ca (green) and Mg (black) total weathering (10^1^2 mol/yr)');
% xlim([2e5 2.75e5]);
% ylim([0 5]);
% 
% subplot(4,1,2)
% plot(t*10/1e3,Mg_sil/1e12/10,'g','Linewidth',2);
% hold on;
% %plot(t*10/1e3,fs_Mg_W,'k','Linewidth',2);
% xlabel('Time (yrs)');
% ylabel('%');
% title('fraction silicate W for Ca (green) and Mg (black)');
% xlim([2e5 2.75e5]);
% ylim([0 5]);
% 
% subplot(4,1,3)
% plot(t*10/1e3,MgCa_W,'g','Linewidth',2);
% hold on;
% plot(t*10/1e3,MgCa_Carb,'k','Linewidth',2);
% plot(t*10/1e3,Jprime(80,:),'o','Linewidth',2);
% title('Mg/Ca of weathering (green) and carbonate sink (black)');
% ylabel('mol/mol');
% xlabel('Time (yrs)');
% ylim([0 1]);
% xlim([2e5 2.75e5]);
% 
% subplot(4,1,4)
plot(t*10/1e3,Mg_sil/10/1e12,'r','Linewidth',2);
hold on;
plot(t*10/1e3,Mg_LHy/10/1e12,'b','Linewidth',2);
plot(t*10/1e3,(Mg_Hy+Mg_LHy)/10/1e12,'k','Linewidth',2);
ylabel('mol Mg as hydrothermal sink (10^1^2 mol/yr)');
xlabel('Time (yrs)');
xlim([2e5 2.75e5]);

%%
print -dpdf;

figure(4)

subplot(4,1,1)
%plot(t*10/1e3,Ca_Carb/1e12/10,'g','Linewidth',2);
plot(t*10/1e3,(Precip-Diss)./Precip,'k','Linewidth',2);
hold on;
%plot(t*10/1e3,Diss/1e12/10,'r','Linewidth',2);
%plot(t*10/1e3,Mg_Carb/1e12/10,'k','Linewidth',2);
xlabel('Time (yrs)');
ylabel('10^1^2 mol/yr');
title('Ca (green) and Mg (black) in carbonate sink (10^1^2 mol/yr)');
xlim([2e5 2.75e5]);
%ylim([0 150]);

subplot(4,1,2)
plot(t*10/1e3,Mg_dol/1e12/10,'g','Linewidth',2);
hold on;
%plot(t*10/1e3,fs_Mg_W,'k','Linewidth',2);
xlabel('Time (yrs)');
ylabel('10^1^2 mol Mg/yr');
title('dolomite precipitation');
xlim([2e5 2.75e5]);
ylim([0 3]);

subplot(4,1,3)
plot(t*10/1e3,dMgW,'k','Linewidth',2);
hold on;
plot(t*10/1e3,dCaW,'g','Linewidth',2);
plot(t*10/1e3,Jprime(70,:),'o','Linewidth',2);
title('delta Mg (black) and delta Ca (green) of total weathering');
ylabel('per mil');
xlabel('Time (yrs)');
%ylim([0 1]);
xlim([2e5 2.75e5]);

subplot(4,1,4)
plot(t*10/1e3,CO3s*1e6,'Linewidth',2);
hold on;
plot(t*10/1e3,CO3d*1e6,'g','Linewidth',2);
ylabel('CO3');
xlabel('Time (yrs)');
xlim([2e5 2.75e5]);


print -dpdf;

figure(5)

subplot(3,1,1)

plot(t*10/1e3,Jprime(25,:)./Jprime(7,:),'k','Linewidth',2);
hold on;
plot((75-age).*1e3+2e5,d26Mg,'o');
plot((75-F_time).*1e3+2e5,d26MgF,'ro');
ylim([-3 1]);
ylabel('d26Mg (per mil)');
xlabel('Time (yrs)');
title('d26Mg-seawater vs Time (yr)');
xlim([2e5 2.75e5]);

subplot(3,1,2)
plot(t*10/1e3,Jprime(23,:)./Jprime(5,:),'Linewidth',2);
hold on;
%plot(t*10/1e3,Vbl(20,:),'g','Linewidth',2);
%plot((65-age).*1e3+1e5,d26Mg,'o');

ylabel('d44Ca (per mil)');
xlabel('Time (yrs)');
title('d44Ca-seawater vs Time (yr)');
xlim([2e5 2.75e5]);
%ylim([1.5 2]);

subplot(3,1,3)
plot(2.74e5-Sr_t*1e3,Srisotope,'o','Linewidth',2);
hold on;
plot(t*10/1e3,dSrSW,'k','Linewidth',3);
ylabel('87Sr/86Sr');
xlabel('Time (yrs)');
title('Sr isotopes');
xlim([2e5 2.75e5]);
ylim([0.706 0.710]);


print -dpdf;
figure(6)

subplot(3,1,1)
plot(t*10/1e3,Jprime(44,:),'k','Linewidth',2);
hold on;
plot(t*10/1e3,Jprime(50,:),'g','Linewidth',2);
plot(t*10/1e3,KspCs(:),'r','Linewidth',2);
plot(t*10/1e3,KspCd(:),'o','Linewidth',2);
ylabel('Ksp-calcite');
xlabel('Time (yrs)');
title('Ksp-calcite vs Time (yr)');
xlim([2e5 2.75e5]);

subplot(3,1,2)
plot(t*10/1e3,Jprime(41,:),'k','Linewidth',2);
hold on;
plot(t*10/1e3,Jprime(47,:),'g','Linewidth',2);
ylabel('K1');
xlabel('Time (yrs)');
title('K1 vs Time (yr)');
xlim([2e5 2.75e5]);

subplot(3,1,3)
plot(t*10/1e3,Jprime(42,:),'k','Linewidth',2);
hold on;
plot(t*10/1e3,Jprime(48,:),'g','Linewidth',2);
ylabel('K2');
xlabel('Time (yrs)');
title('K2 vs Time (yr)');
xlim([2e5 2.75e5]);


print -dpdf;

figure(7)

subplot(3,1,1)
plot(t*10/1e3,Jprime(1,:)+Jprime(2,:),'k','Linewidth',2);
hold on;
plot(t*10/1e3,Jprime(3,:)+Jprime(4,:),'g','Linewidth',2);
ylabel('Total alkalinity/carbon');
xlabel('Time (yrs)');
title('Ocean alkalinity/carbon vs Time (yr)');
xlim([2e5 2.75e5]);

subplot(3,1,2)
plot(t*10/1e3,ALKbal,'k','Linewidth',2);
hold on;
ylabel('Alkalinity balance');
xlabel('Time (yrs)');
title('Alkalinity balance vs Time (yr)');
xlim([2e5 2.75e5]);

subplot(3,1,3)
plot(t*10/1e3,Cbal,'k','Linewidth',2);
hold on;
ylabel('Carbon balance');
xlabel('Time (yrs)');
title('Carbon balance vs Time (yr)');
xlim([2e5 2.75e5]);

print -dpdf;


% Display fluxes

CaW = Ca_W(end)/10'
MgW = Mg_W(end)/10'
SrW = Sr_W(end)/10'

Casil = Ca_sil(end)/10' 
Mgsil = Mg_sil(end)/10' 
Srsil = Sr_sil(end)/10' 

Cacarb = (Ca_W(end)-Ca_sil(end))/10'
Mgcarb = (Mg_W(end)-Mg_sil(end))/10'
Srcarb = (Sr_W(end)-Sr_sil(end))/10'

silW = sil_W(end)/10' 
carbW = carb_W(end)/10'

VCO2 = V_CO2(end)/10'
farc = f_arc(end)/10'

CaHy = Ca_Hy(end)/10'
MgHy = Mg_Hy(end)/10'
SrHy = Sr_Hy(end)/10'
Mg_totHy = Mg_totHy(end)/10'

CaCarb = Ca_Carb(end)/10' 
MgCarb = Mg_Carb(end)/10' 
SrCarb = Sr_Carb(end)/10' 

Cadol = Ca_dol(end)/10' 
Mgdol = Mg_dol(end)/10' 

MgCaCarb = MgCa_Carb(end)/10' 

Cabal = Ca_bal(end)/10'