clear
close all
dbstop if error


p = 3;

[gf,opTable] = genPrimeField(p);

fprintf(['GF(' num2str(p) ') = %s\n'],num2str(gf));

fprintf('Addition\n');
opTable.addition

fprintf('Multiplication (Zero row/column not shown)\n');
opTable.mult(2:end,2:end)


% primeFieldVal = 2;
% order = 16;
% 
% gf = genGF(order,[1 1 0 0 1],primeFieldVal)

% primeFieldVal = 3;
% order = 9;
% primCoeffs = [2 1 1];
% 
% gf = genGF(order,primCoeffs,primeFieldVal)

% primeFieldVal = 2;
% order = 32;
% primCoeffs = [1 0 1 0 0 1];
% 
% gf = genGF_test(order,primCoeffs,primeFieldVal)