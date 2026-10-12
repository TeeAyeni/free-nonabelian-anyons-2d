function Tn = GenerateFusionBasis(c0, a, N, c)
% function generates all the fusion basis of a chain of N anyons of model
% 'Anyon Model' (to be specified from the main program).
% c0 is the left boundary charge, a is the charge on every physical site, N
% is the number of anyons in the chain, and c is the final charge outcome,
% i.e. the right boundary charge.

% if N==0, then there is no particle of type a to fuse, set a = 0 (vacuum)
if (N==0)
    % Hence, check if c0  is to equal to c    
    Tn=[]; 
    if (isequal(c0, c))
        Tn = c;         
    end
    return
elseif (N<0)
    error('Do not know how to fuse negative amount of particles');
end

% For nontrivial case, N>=1
To = c0; Tn = [];
i = 1;
while (i <= N-1)
    Tn = [];
    for ka=1:size(To,1)
        ja=To(ka,end);
        iab=FuseAnyons(ja, a);
        for kab=1:size(iab,1)
            jab=iab(kab,1);
            newConfig = [To(ka, 1 : end), jab];
            Tn(end+1, :) = newConfig;
        end
    end
    i = i + 1;
    To = Tn;   % re-initialise To to free up Tn
end


% Fuse table with the last charge a_N to generate fusion basis with the 'c' final fusion outcome.
if (i==N)
    Tn = [];
    for ka=1:size(To,1)
        ja=To(ka,end);
        iab=FuseAnyons(ja, a);
        for kab=1:size(iab,1)
            jab=iab(kab,1);
            if (isequal(jab, c))
                newConfig = [To(ka, 1 : end), jab];
                Tn(end+1, :) = newConfig;
            end
        end
    end
end

end