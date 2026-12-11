function [Kh, K1, K2, K1s, KspC, Kw, Kb] = KcarbMg(Temp, Sal, Press);

    R = 83.131;              % Gas constant
    
for n = 1:2;
    
    %K1
    tmpk1np = 0.0846834.*Sal(n)-0.00654208.*(Sal(n)).^(3/2)+log(1-0.001005.*Sal(n));
    K1np(n) = exp(2.83655-2307.1266./(Temp(n)+273.15)-1.5529413.*log(Temp(n)+273.15)-(0.207608410+4.0484./(Temp(n)+273.15)).*(Sal(n)).^(1/2)+tmpk1np);
    DVk1 = -25.50+0.1271.*Temp(n);
    kapk1 = -0.00308+Temp(n).*0.0877.*10^-3;
    K1(n) = K1np(n).*exp(-DVk1.*Press(n)./(R.*(Temp(n)+273.15))+0.5.*((kapk1.*(Press(n)).^2)./(R.*(Temp(n)+273.15))));
    pkK1 = -log10(K1(1));
    
    %K2
    tmpk2np = 0.1130822.*Sal(n)-0.00846934.*(Sal(n)).^(3/2)+log(1-0.001005.*Sal(n));
    K2np(n) = exp(-9.226508-3351.6106./(Temp(n)+273.15)-0.2005743.*log(Temp(n)+273.15)-(0.106901773+23.9722./(Temp(n)+273.15)).*(Sal(n)).^(1/2)+tmpk2np);
    DVk2 = -15.82-0.0219.*Temp(n);
    kapk2 = 0.00113-Temp(n).*0.1475.*10^-3;
    K2(n) = K2np(n).*exp(-DVk2.*Press(n)./(R.*(Temp(n)+273.15))+0.5.*((kapk2.*(Press(n)).^2)./(R.*(Temp(n)+273.15))));
    pkK2 = -log10(K2(1));
    
    %K1s (No pressure correction)
    K1s(n) = 10^-(-98.080 + 5765.4/(Temp(n)+273.15) + 15.0455*log(Temp(n)+273.15) - 0.157*Sal(n)^(1/2) + 0.0135*Sal(n));
    
    %Kh (CO2)
    Kh(n) = exp(9345.17./(Temp(n)+273.15)-60.2409+23.3585.*log((Temp(n)+273.15)./100)+Sal(n).*(0.023517-0.00023656.*(Temp(n)+273.15)+0.0047036.*((Temp(n)+273.15)./100).^2));
    
    %Calcite/Aragonite Solubility (KspC/KspA)
    tmpkspcnp = (-0.77712+0.0028426.*(Temp(n)+273.15)+178.34./(Temp(n)+273.15)).*(Sal(n)).^(1/2)-0.07711.*Sal(n)+0.0041249.*(Sal(n)).^(1.5);
    KspCnp(n) = 10.^(-171.9065-0.077993.*(Temp(n)+273.15)+2839.319./(Temp(n)+273.15)+71.595.*log10(Temp(n)+273.15)+tmpkspcnp);
    DVkspc = -48.76+0.5304.*Temp(n);
    kapkspc = -0.01176+Temp(n).*0.3692.*10^-3;
    KspC(n) = KspCnp(n).*exp(-DVkspc.*Press(n)./(R.*(Temp(n)+273.15))+0.5.*((kapkspc.*(Press(n)).^2)./(R.*(Temp(n)+273.15))));
    pkKspC = -log10(KspC(1));
    pkKspCnp = -log10(KspCnp(1));
    
    %Kh (O2)
    %Ts(n) = log((298.15-Temp(n))*(273.15+Temp(n))^-1);
    
    %tmpkho = (5.80818 + 3.20684*(Ts(n)) + 4.11890*(Ts(n))^2 + 4.93845*(Ts(n))^2 + 4.93845*(Ts(n))^3 + 1.01567*(Ts(n))^4 + 1.41575*(Ts(n))^5 + -1.32412e-7*Sal(n)^2);
    %KhO(n) = (1e-6*exp(tmpkho + Sal(n)*(-7.01211e-3 + -7.25958e-3*(Ts(n)) + -7.93334e-3*(Ts(n))^2 + -5.54491e-3*(Ts(n))^3)))/0.21;
    
    %Kw
    Kw(n) = exp(148.96502 - 13847.26./(Temp(n)+273.15) - 23.6521.*log(Temp(n)+273.15) + (118.67./(Temp(n)+273.15) - 5.977 + 1.0495.*log(Temp(n)+273.15)).*(Sal(n)).^(1/2) - 0.01615.*Sal(n));
    
    
    tmp1 =  (-8966.90-2890.53*sqrt(Sal(n))-77.942*Sal(n)+1.728*Sal(n).^(3./2.)-0.0996*Sal(n).*Sal(n));
    tmp2 =   +148.0248+137.1942*sqrt(Sal(n))+1.62142*Sal(n);
    tmp3 = +(-24.4344-25.085*sqrt(Sal(n))-0.2474*Sal(n)).*log(Temp(n)+273.15);

    lnKb(n) = tmp1 ./(Temp(n)+273.15) + tmp2 + tmp3 + 0.053105*sqrt(Sal(n)).*(Temp(n)+273.15);
    Kb(n) = exp(lnKb(n));


end



