clear; clc;

% Simulated annealing para el matching network de 5 elementos

load freqZSZL.mat      % f, Z_S, Z_L
freq = f;
ZS   = Z_S;
ZL   = Z_L;

% Cada componente dentro de sus límites (aquí ejemplo tipo C en pF)
lb = [1 1 1 1 1];
ub = [80 80 80 80 80];

nvar = numel(lb);

% Parámetros SA (según esquema de las transparencias)
T0        = 1.0;
T         = T0;
rT        = 0.85;   % factor de enfriamiento
Ns        = 20;     % veces que se explora el espacio antes de ajustar v
NT        = 8;      % ajustes de v antes de reducir T
epsConv   = 1e-4;
maxTsteps = 40;

% Punto inicial aleatorio dentro de [lb,ub]
x     = lb + rand(1,nvar).*(ub - lb);
fval  = obj_matching_network(x,freq,ZS,ZL);
x_opt = x;
f_opt = fval;

% Vector de exploración inicial
v = (ub - lb)/4;

f_opt_old = f_opt;

for itT = 1:maxTsteps

    for itAdj = 1:NT

        accCount = zeros(1,nvar);

        for it = 1:Ns
            for j = 1:nvar

                % Propuesta variando sólo x_j
                x_new      = x;
                r          = 2*rand - 1;     % en [-1,1]
                x_new(j)   = x_new(j) + r*v(j);
                x_new      = max(lb, min(ub, x_new));

                f_new = obj_matching_network(x_new,freq,ZS,ZL);

                % Criterio de aceptación tipo Metropolis
                if f_new <= fval
                    accept = true;
                else
                    epsM   = exp(-(f_new - fval)/T);
                    accept = (rand < epsM);
                end

                if accept
                    x    = x_new;
                    fval = f_new;
                    accCount(j) = accCount(j) + 1;

                    if fval < f_opt
                        x_opt = x;
                        f_opt = fval;
                    end
                end
            end
        end

        % Ajuste de v para cada parámetro según ratio de aceptación
        racc = accCount / Ns;
        for j = 1:nvar
            if racc(j) > 0.6
                v(j) = v(j) * (1 + 5*(racc(j) - 0.6));
            elseif racc(j) < 0.4
                v(j) = v(j) / (1 + 5*(0.4 - racc(j)));
            end
        end
    end

    % Criterio de parada sencillo
    if abs(f_opt - f_opt_old) < epsConv
        break;
    end
    f_opt_old = f_opt;

    % Reinicio en el mejor punto y enfriamiento
    x    = x_opt;
    fval = f_opt;
    T    = rT*T;
end

fprintf("Resultado SA:\n");
fprintf("  f_opt (SA)   = %.6f\n", f_opt);
fprintf("  x_opt (SA)   = "); disp(x_opt);

% Refinamiento local con fmincon y mismas cotas
obj_loc = @(xx) obj_matching_network(xx,freq,ZS,ZL);

opts = optimoptions('fmincon',...
                    'Display','off',...
                    'Algorithm','interior-point');

[x_loc,f_loc] = fmincon(obj_loc,x_opt,[],[],[],[],lb,ub,[],opts);

fprintf("\nRefinamiento local:\n");
fprintf("  f_opt (local) = %.6f\n", f_loc);
fprintf("  x_opt (local) = "); disp(x_loc);
