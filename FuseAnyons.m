function c = FuseAnyons(a,b)

% save the fusion rules for several known anyon models
global WhichAnyon

% use a cell matrix to encode the fusion rules.
switch WhichAnyon
    case 'Ising'
        % Ising anyon fusion rules
        % 0 x a= a; 0.5 x 0.5 = 0+1; 0.5 x 1 = 1 x 0.5 = 0.5; 1 x 1 = 0;
        % use a cell matrix to encode the fusion rules.
        F = {0, 0.5, 1; 0.5, [0 1]', 0.5; 1, 0.5, 0};
        c = F{2*a+1, 2*b+1};
        
    case 'Fibonacci'
        % Fusion rules: 1 x 1 = 0 + 1; 0 x 1 = 1 x 0 = 1;
        F = {0 , 1; 1, [0 1]'};
        c = F{a+1, b+1};
        
    case 'HCB'
        c=a+b;
        
    case 'Fermion'
        F = {0, 1; 1, 0};
        c = F{a+1, b+1};
        
    
    case 'HCIsing'
        % read the anyonic and abelian charge
        aa=a(1,1); za=a(1,2);   % anyonic & abelian charge
        bb=b(1,1); zb=b(1,2);
        % anyonic fusion rule
        F = {0, 0.5, 1; 0.5, [0 1]', 0.5; 1, 0.5, 0};
        cc = F{2*aa+1, 2*bb+1}; % direct anyonic fusion
        zab = za+zb;    % abelian fusion rule
        % create fusion output
        c = zeros(size(cc,1),2);
        % copy cc into col1 of c and zab into col 2
        c(:,1) = cc; c(:,2)=zab;
        
    case 'HCFib'
        aa = a(1,1); za = a(1,2);   % anyonic & abelian charge
        bb = b(1,1); zb = b(1,2);
        % anyonic fusion rule
        F = {0 , 1; 1, [0 1]'};
        cc = F{aa+1, bb+1};
        zab = za+zb;    % abelian fusion rule
        % create fusion output
        c = zeros(size(cc,1),2);
        % copy cc into col1 of c and zab into col 2
        c(:,1) = cc; c(:,2)=zab;
        
        
    case 'HCFermion'
        aa = a(1,1); za = a(1,2);   % anyonic & abelian U(1) charge
        bb = b(1,1); zb = b(1,2);
        % anyonic fusion rule
        F = {0 , 1; 1, 0};
        cc = F{aa+1, bb+1};
        zab = za+zb;    % abelian fusion rule
        % create fusion output
        c = zeros(size(cc,1),2);
        % copy cc into col1 of c and zab into col 2
        c(:,1) = cc; c(:,2)=zab;
    
    otherwise
        disp('Sorry! Anyon model not supported yet')
end  % switch


end
