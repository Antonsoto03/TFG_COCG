function [x,iter,resvec,flag] = cocg(A,b,x0,tol,maxIter)
%COCG  Conjugate Orthogonal Conjugate Gradient (van der Vorst y Melissen, 1990)
%   [x,iter,resvec,flag] = cocg(A,b,x0,tol,maxIter) resuelve A*x = b con A
%   compleja simetrica (A.' = A), no necesariamente hermitiana.
%
%   resvec(k+1) = norma del residuo actualizado por recurrencia tras k pasos.
%   flag = 0: converge            flag = 1: se alcanza maxIter
%   flag = 2: breakdown, r.'*r = 0 con r ~= 0
%   flag = 3: breakdown, p.'*A*p = 0
%
%   Cambios respecto a la version del TFG (junio de 2025):
%     * beta_0 = (r1.'*r1)/(r0.'*r0); antes se imponia beta_0 = 0, lo que
%       equivale a reiniciar el metodo tras la primera iteracion.
%     * Los tests de breakdown son relativos (invariantes de escala) y se
%       detecta tambien r.'*r = 0.
%     * Se comprueba que A es simetrica.
%     * iter es el numero de iteraciones realizadas en todos los casos.

    epsBd = 1e-14;                          % umbral relativo de breakdown

    if norm(A - A.',1) > 1e-12*norm(A,1)
        error('COCG:notSymmetric','COCG requiere A.'' = A.');
    end

    x      = x0;
    r      = b - A*x;                       % r_0
    p      = r;                             % p_0
    rho    = r.'*r;                         % [r_0,r_0], sin conjugar
    normb  = norm(b);  if normb == 0, normb = 1; end
    resvec = zeros(maxIter+1,1);
    resvec(1) = norm(r);
    iter   = 0;
    flag   = 1;

    if resvec(1) <= tol*normb
        flag = 0;
    end

    while flag == 1 && iter < maxIter
        if abs(rho) <= epsBd*norm(r)^2
            flag = 2;  break
        end
        q     = A*p;
        denom = p.'*q;                      % [p_k,A p_k]
        if abs(denom) <= epsBd*norm(p)*norm(q)
            flag = 3;  break
        end
        alpha = rho/denom;

        x = x + alpha*p;
        r = r - alpha*q;
        iter = iter + 1;
        resvec(iter+1) = norm(r);
        if resvec(iter+1) <= tol*normb
            flag = 0;  break
        end

        rhoNew = r.'*r;
        p      = r + (rhoNew/rho)*p;        % valido tambien para k = 0
        rho    = rhoNew;
    end

    resvec = resvec(1:iter+1);
    switch flag
        case 1, warning('COCG:NoConverge','No converge tras %d iteraciones.',iter);
        case 2, warning('COCG:breakdown','r^T r = 0 con r ~= 0 (k = %d).',iter);
        case 3, warning('COCG:breakdown','p^T A p = 0 (k = %d).',iter);
    end
end
