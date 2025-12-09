function [rho] = matchingnetwork5(p,f,Z_S,Z_L)
%MATCHINGNETWORK5 computes the reflection coefficient of a 
%                 complex-impedance matching network with 5 elements.
%   [rho] = MATCHINGNETWORK5(p,f,Z_S,Z_L)
%
%   p(5) = vector of parameters
%   f = frequency (GHz)     (vector, same size as Z_S and Z_L)
%   Z_S = source impedance (ohms)
%   Z_L = load impedance (ohms)
%
%   rho = reflection coefficient at frequencies f

jomega=2j*pi*f;

% Parameters to immittances
if p(1)>=0
    L=p(1)+4; % nH
    Zs1=jomega*L;
else
    C=(-p(1)+1)/1000; % nF
    Zs1=1./(jomega*C);
end
if p(2)>=0
    L=p(2)+4; % nH
    Yp2=1./(jomega*L);
else
    C=(-p(2)+1)/1000; % nF
    Yp2=jomega*C;
end
if p(3)>=0
    L=p(3)+4; % nH
    Zs3=jomega*L;
else
    C=(-p(3)+1)/1000; % nF
    Zs3=1./(jomega*C);
end
if p(4)>=0
    L=p(4)+4; % nH
    Yp4=1./(jomega*L);
else
    C=(-p(4)+1)/1000; % nF
    Yp4=jomega*C;
end
if p(5)>=0
    L=p(5)+4; % nH
    Zs5=jomega*L;
else
    C=(-p(5)+1)/1000; % nF
    Zs5=1./(jomega*C);
end

% Reflection coefficient calculation
Zin=Zs1+1./(Yp2+1./(Zs3+1./(Yp4+1./(Zs5+Z_L))));
rho=(Zin-conj(Z_S))./(Zin+conj(Z_S));

end
