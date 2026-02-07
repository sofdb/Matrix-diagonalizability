
%funzione che calcola la molteplicità geometrica
function k = multgeo(A, l, toll)

    if size(A,1) ~= size(A,2) 
        error('Errore: la matrice fornita è rettangolare.');
    else 
        if toll <= 0
            error('Errore: tolleranza negativa');
        end
    end

% calcolo la matrice b = A - (lambda * I) 
    B = A - (l * eye(size(A)));

    [~, U, ~] = lu(B);  % Fattorizzazione LU con pivoting parziale 

    k = sum(abs(diag(U)) < toll);  
end
