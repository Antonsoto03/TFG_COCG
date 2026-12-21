%PRINCOCG  Ejemplo de uso de cocg.m
%
% AVISO sobre young1c, young2c, young3c y young4c (Matrix Market): la cabecera
% de esos ficheros dice "symmetric", pero contienen los dos triangulos y los
% datos no son simetricos. mmread respeta la cabecera y devuelve
% T + T.' - diag(diag(T)), una matriz simetrica distinta de la almacenada (T).
% Es la lectura que usa el propio NIST, pero no es la matriz original. Vease
%   https://math.nist.gov/MatrixMarket/data/Harwell-Boeing/acoust/young1c.html

caso = 'aleatoria';        % 'aleatoria' | 'qc324' | 'young2c' | 'young4c' | ...

rng(0)                     % matriz y termino independiente reproducibles
switch caso
    case 'aleatoria'
        A = rnd_csPD(1200,0.4);
    otherwise
        A = mmread([caso '.mtx']);
end

n       = size(A,1);
b       = randn(n,1) + 1i*randn(n,1);
x0      = zeros(n,1);
tol     = 1e-8;
maxIter = 10000;

solexac = A\b;
[xSol,numIter,resvec,flag] = cocg(A,b,x0,tol,maxIter);

fprintf('n = %d, flag = %d, iteraciones = %d\n',n,flag,numIter);
fprintf('residuo verdadero relativo = %.2e\n',norm(b - A*xSol)/norm(b));
fprintf('error relativo             = %.2e\n',norm(xSol - solexac)/norm(solexac));
semilogy(0:numIter,resvec/norm(b)), grid on
xlabel('iteracion'), ylabel('||r_k|| / ||b||')
