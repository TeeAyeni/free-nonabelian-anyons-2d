function D = TotalQuantumDimension(WhichAnyon)


switch WhichAnyon
    
    case 'Fibonacci'
        phi = (1+sqrt(5))/2;
        D = sqrt(1 + phi^2);
        
    case 'Ising'
        D = sqrt(1 + 1 + 2);
        
    case 'HCB'
        D = 1;
        
    case 'Fermion'
        D = 1; 
    
    otherwise
        error([WhichAnyon, ', not yet supported'])
    
end

end