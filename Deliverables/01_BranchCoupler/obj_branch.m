function e = obj_branch(x,f,f1,f2,RLdesired,ISOdesired,wref)
% x = [wh1,wh2,wr1,wr2,lh1,lh2,lr]

    % 1. Desempaquetar dimensiones
    wh1 = x(1); wh2 = x(2);
    wr1 = x(3); wr2 = x(4);
    lh1 = x(5); lh2 = x(6); lr = x(7);

    % 2. Evaluar S-parameters en todas las frecuencias f
    [s11,s21,s31,s41] = microstripbranchlinecoupler( ...
        wref,wh1,wh2,wr1,wr2,lh1,lh2,lr,f);

    RL  = -20*log10(abs(s11));
    DIR = -20*log10(abs(s21));
    COU = -20*log10(abs(s31));
    ISO = -20*log10(abs(s41));

    % 3. Puntos SOLO en banda [f1,f2]
    inds = (f >= f1 & f <= f2);

    RLb  = RL(inds);
    ISOb = ISO(inds);
    DIRb = DIR(inds);
    COUb = COU(inds);

    % 4. Errores de especificación SOLO si se violan
    eRL  = max(0, RLdesired  - RLb);
    eISO = max(0, ISOdesired - ISOb);

    % 5. Desbalance máximo en banda
    Delta = max(abs(DIRb - COUb));

    % 6. Pesos
    wRL  = 2;
    wISO = 2;
    wBAL = 1;

    % 7. Vector total de errores
    e = [ wRL*eRL(:) ; ...
          wISO*eISO(:) ; ...
          wBAL*Delta ];
end
