 
function K = GeneratePositionConfigsOn1DLatticeHCB(N, L)
%
% N is the number of particles
% L is the dimension of the 1-D lattice

P = zeros(1,N);  % P for pointer index; start all particles at initial position 'zero'
D = L*ones(1,N);   % dimension of the set of indices (aka iterators)

% @@@ Can improve efficiency by setting a variable D;
% e.g. for two particles on 3 sites, we know that the last position the
% first particle can occupy is 2 so as to accommodate for the third
% particle on site 3. We can generalize this by using a formula to
% initialise D.

i = 1;
finished = false;
K = [];  % saves configurations

while (~finished)
    
    if (P(1) == D(1))
        finished = true;
    end
    
    if(P(i) < D(i) && i < N)
        P(i) = P(i) + 1;
        
        P(i+1) = P(i);   % initial value for the next iterator
        
        i = i + 1;  % move pointer forward
        
    elseif (P(i) == D(i))
        i = i - 1;  % move pointer backwards
        
    elseif (P(i) < D(i) && i==N)
        P(i) = P(i) + 1;
        if ((P(i) == D(i)) && (i>1))
            i = i -1;
        end
        K(end+1, :) = P;           % This is when I have generated the configurations
    end
end

end
