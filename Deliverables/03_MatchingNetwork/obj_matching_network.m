function val = obj_matching_network(x,freq,ZS,ZL)
% Función objetivo para el matching network de 5 elementos

% matchingnetwork5 devuelve el coeficiente de reflexión conjugado
gamma = matchingnetwork5(x,freq,ZS,ZL);

% criterio minimax sobre todo el barrido en frecuencia
val = max(abs(gamma));
end
