function A = ParticleSet(WhichAnyon)
% The particle set is the set of anyonic charges in the theory.

switch WhichAnyon
    case 'Fibonacci'
        A = [0, 1];
        
    case 'Ising'
        A = [0, 0.5, 1];
        
    case 'HCB'
        A = 'Set of positive integer';
        
    case 'Fermion'
        A = [0, 1];
        
    otherwise
        error([WhichAnyon ' not yet ssupported'])
        
end
end