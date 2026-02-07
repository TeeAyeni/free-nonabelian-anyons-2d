function dim = qd(a)
% returns quantum dimension of anyon a

global WhichAnyon level_k;

if strcmp(WhichAnyon, 'Fibonacci')
    if (a == 0)
        dim = 1;
    else
        dim = (1+sqrt(5))/2; %golden mean
    end 
    
elseif strcmp(WhichAnyon, 'Ising')
    if (a==0 || a==1)
        dim = 1;
    else
        dim = sqrt(2);
    end
    
elseif strcmp(WhichAnyon, 'HCB')
      dim=1;        
      
elseif strcmp(WhichAnyon, 'Fermion')
     dim=1;
     
elseif strcmp(WhichAnyon, 'yanglee')
    if (a == 0)
        dim = 1;
    else
        phi = (1+sqrt(5))/2;
        dim = 1 - phi;
    end
    
elseif strcmp(WhichAnyon, 'su2')
    dim = 2*a+1;
    
elseif strcmp(WhichAnyon, 'su2_4')
%     zz = sin((2*a+1)*pi/(level_k+2));
%     xx = sin(pi/(level_k+2));
%     dim = zz/xx; %2*cos(pi/(level_k+2));
    dim = quantumInteger(2*a+1,level_k);
    
elseif strcmp(WhichAnyon, 'Z2')
    dim = 1;
    
elseif strcmp(WhichAnyon, 'RD2')
    % charges are numbered A->0, B1->1, B2->2, B3->3, P->4,
    if a~=4
        dim = 1;
    else
        dim = 2;
    end
    
elseif strcmp(WhichAnyon, 'HCIsing')
    aa=a(1,1); % anyonic charge
    if (aa==0 || aa==1)
        dim = 1;
    else
        dim = sqrt(2);
    end
    
elseif strcmp(WhichAnyon, 'HCFib')
    aa=a(1,1); % anyonic charge
    if (aa==0)
      dim = 1;
    else
      dim = (1+sqrt(5))/2; %golden mean
    end
    
elseif strcmp(WhichAnyon, 'HCFermion')
    dim=1; 
end
end
