function cc = ConjugateCharge(c)
% c is the charge of the anyon
% cc is conjugate charge

global WhichAnyon 

switch WhichAnyon
    case 'Fibonacci'
        A = [0, 1];
        AC = [0, 1]; 
        cc = AC(c+1);
        
    case 'Ising'
        A = [0, 0.5, 1];
        AC = [0, 0.5, 1];
        cc = AC(2*c+1); 
        
    case 'HCB'
        cc= -c; 
        
    case 'Fermion'
        cc = -c; 
        
    otherwise 
        error([WhichAnyon ' not yet ssupported'])
    
end


end