
% Funzione per calcolare f_A(z) e g_A(z)
function [f, g] = myobjective(z, A)
    B = A - z * eye(size(A));   % Costruisce la matrice (A - zI)
    [L, U, P] = lu(B);  % Fattorizzazione LU
    
    % det(L) = 1 qindi posso ignorare
    detU = prod(diag(U)); % Determinante della matrice triangolare superiore = produttoria degli elementi diagonali
    
    detP = det(P);
    detB = detU / detP; % Determinante della matrice B(z)
    f = detB;   % Assegna il determinante a f_A(z)
    
    % Calcola la traccia dell'inversa di B(z) tramite la risoluzione LU
    I = eye(size(B));
    Y = L \ (P * I);
    invB = U \ Y;
    g = 1 / trace(invB);    % Approssimazione della derivata f'_A(z)
end
