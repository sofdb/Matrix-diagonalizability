
% Funzione per calcolare la molteplicità algebrica di un autovalore
% Implementa il metodo di Newton modificato
function [l, m, flag] = multalg(A, l0, toll, iter, max_iter, caso)
    
    if size(A,1) ~= size(A,2) 
        error('Errore: la matrice fornita è rettangolare.');
    elseif toll <= 0
        error('Errore: tolleranza negativa');
    end

    m = 1; 
    [steps, flag, l] = newtonMethod(A, l0, toll, iter, m, caso); % metodo di newton standard con molteplicità 1
    
    if flag == 1
        return; 
    end
    
    % Estimazione della molteplicità
    curr = steps(end); 
    prec = steps(end - 1); 
    m = 1 / (1 - (curr / prec)); % Euristica per stimare la molteplicità

    % Arrotondamento iterativo della molteplicità algebrica
    for i = 1:10
        [~, flag, l] = newtonMethod(A, l0, toll, max_iter, m, caso);
        if flag == 1
            m = round(m);  
            return;
        end
        m = m + 1;
    end
    
    % Se nessuna soluzione soddisfacente è trovata
    m = nan;
    l = nan;
    flag = 0;
end

% Metodo di Newton per stimare gli autovalori
function [steps, flag, x] = newtonMethod(A, x0, toll, max_iter, m, caso)
    steps = zeros(1, max_iter);
    x = x0;
    flag = 0;
    
    for k = 1:max_iter
        x_prev = x;
        [~, g] = myobjective(x_prev, A);
        x = x_prev + m * g;  % Metodo di Newton modificato se m != 1
        
        step = abs(x - x_prev); % Scarto tra iterazioni consecutive
        if step < toll  % Criterio di arresto
            flag = 1;
            steps = steps(1:k);
             figure;
             plot(1:length(steps), steps, '-o');
             xlabel('Iterazione');
             ylabel('Errore (|x_(k+1) - x_k|)');
             title('Convergenza Newton - caso: %s', caso);
             grid on;
            return;
        end
        steps(k) = step; 
    end
end
