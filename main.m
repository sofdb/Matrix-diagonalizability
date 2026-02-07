% Funzione per generare la matrice
function A = matrix_generator(autovalori, molt_geom, molt_alg)
    
    input_sizes_controll(autovalori, molt_geom, molt_alg);
    J = jordan_blk_mat(autovalori, molt_geom, molt_alg);
    [Q, ~] = qr(randn(size(J)));
    A = Q' * J * Q;

end

% Funzione di controllo corretteza input
function input_sizes_controll(autovalori, molt_geom, molt_alg)
    if ~isvector(autovalori) || ~isvector(molt_geom) || ~isvector(molt_alg) || length(autovalori) ~= length(molt_geom) || length(molt_geom) ~= length(molt_alg)
        
        error('I vettori di autovalori, molteplicità geometrica e molteplicità algebrica devono averer la stessa lunghezza');
   
    end
end

% Funzione che crea la matrice a blocchi di Jordan 
function J = jordan_blk_mat(autovalori, molt_geom, molt_alg)
    J = [];

    for i = 1:length(autovalori) %itera su ogni autovalore
        lambda = autovalori(i);
        molt_alg_distribuire = molt_alg(i);
        
        % crea blocchi di jordan per ogni autovalore
        for j = 1 : (molt_geom(i) - 1)
            dim = floor(molt_alg(i) / molt_geom(i)); % calcola dimensione blocco di jordan
            molt_alg_distribuire = molt_alg_distribuire - dim;
            j_block = create_j_block(lambda, dim); % crea blocco di Jordan
            J = blkdiag(J, j_block);
        end

        % Crea l'ultimo blocco di Jordan per la molteplicità residua
        j_block = create_j_block(lambda, molt_alg_distribuire);
        J = blkdiag(J, j_block); % crea una matrice a blocchi diagonale
    end
end

% Funzione che costruisce un singolo blocco della matrice di Jordan  di dimensione dim associato all'autovalore lambda
function j_block = create_j_block(lambda, dim)
    
    j_block = diag(lambda * ones(1,dim)) + diag(ones(dim - 1,1), 1);

end

% Funzione che controlla che una matrice sia diagonalizzabile
function flagD = isDiagonazible(autovalori_mat, A, caso)

    toll = 1e-6;
    std_max_iter = 5;
    mod_max_iter = 50;

    flagD = 1;

    for autovalore = unique(autovalori_mat)
        
        % Perturbazione sull'autovalore sennò si potrebbero avere problemi nel calcolo della molteplicità algebrica
        [l, m, flagM] = multalg(A, autovalore + 0.001, toll, std_max_iter, mod_max_iter, caso);
        k = multgeo(A, autovalore, toll);

        if k~=m
            flagD = 0;
        end
        
        fprintf('Autovalore stimato: %d\n', l);
        fprintf('Molteplicità geometrica stimata: %d\n', k);
        fprintf('Molteplicità algebrica stimata: %d\n', m);
        fprintf('Flag successo molt.algebrica: %d\n', flagM);
        disp('---------------------------');
    end
end

clc; clear; close all;

% Casistiche
test_cases = {
    % Matrici NON Diagonalizzabili
    {[1, 10, 100], [1, 1, 2], [1, 2, 2]}   % Autovalori ben separati, bassa molteplicità (1-2)
    {[2, 2.05, 2.1], [1, 1, 2], [1, 2, 2]}   % Autovalori raggruppati, bassa molteplicità (1-2)
    {[1, 10, 100], [4, 3, 6], [4, 5, 7]}   % Autovalori ben separati, alta molteplicità (2-6)
    {[2, 2.05, 2.1], [4, 3, 6], [4, 5, 7]}   % Autovalori raggruppati, alta molteplicità (2-6)
    
    % MAtrici Diagonalizzabili
    {[50, 60, 70], [1, 2, 1], [1, 2, 1]}   % Autovalori ben separati, bassa molteplicità (1-2)
    {[7, 7.1, 7.2], [1, 2, 1], [1, 2, 1]}   % Autovalori raggruppati, bassa molteplicità (1-2)
    {[50, 60, 70], [4, 5, 7], [4, 5, 7]}   % Autovalori ben separati, alta molteplicità (3-6)
    {[7, 7.1, 7.2], [4, 5, 7], [4, 5, 7]}   % Autovalori raggruppati, alta molteplicità (2-4)
};

for i = 1:length(test_cases)
    autovalori = test_cases{i}{1};
    molt_geom = test_cases{i}{2};
    molt_alg = test_cases{i}{3};
    
    A = matrix_generator(autovalori, molt_geom, molt_alg);
    fprintf('CASO-%d\n',i);
    disp('Matrice generata:');
    disp(A);

    flag = isDiagonazible(autovalori, A, i);

    if flag==1
        fprintf('La matrice è diagonalizzabile\n\n');
    else
        fprintf('La matrice NON è diagonalizzabile\n\n');
    end

end
