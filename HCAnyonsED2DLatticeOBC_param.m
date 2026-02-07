function HCAnyonsED2DLatticeOBC_param()
% Parameterised version of HCAnyonsED2DLatticeOBC that respects pre-set globals
% If WhichAnyon, N, Lx, Ly, tx, ty are not defined as globals, default values are used.

global WhichAnyon
global Lx Ly N
global tx ty

% Set defaults only if the globals have not been provided
if ~exist('WhichAnyon','var') || isempty(WhichAnyon)
    WhichAnyon = 'HCB';
end
if ~exist('N','var') || isempty(N)
    N = 2;
end
if ~exist('Lx','var') || isempty(Lx)
    Lx = 2; Ly = 2;  % dimension of the lattice
end
if ~exist('tx','var') || isempty(tx)
    tx = 1;  ty = 1; % hopping amplitude
end

L = Lx*Ly;    % total no. of sites

switch WhichAnyon
    case 'Ising'
        a= 0.5;   % anyon charge on the fusion space
        c0 = 0; c = 0; % trivial left boundary charge, trivial total charge

    case 'Fibonacci'
        a=1;
        c0 = 1; c = 1;

    case 'HCB'
        a = 1; c0 = 0; c = sum(ones(1, N));

    case 'Fermion'
        a = 1; c0 = 0; c = sum(ones(1, N));

    otherwise
        disp('Sorry, model not yet supported')

end


% generate all the position configurations of the N particles on the
% linearized 2D lattice.
LinConfigs = GeneratePositionConfigsOn1DLatticeHCB(N, L);

% Generate the basis of fusion space; c0 is the left boundary charge, a is
% the anyon charge 'generator' on chain of N anyons, c is the final charge
% outcome.
FusionConfigs = GenerateFusionBasis(c0, a, N, c);


% generate the 2D coordinates corresponding to the linear position of the
% lattice points on the 2D lattice.
global Coords
Coords = zeros(L,2);
counter = 1;
for i = 1 : Lx
    for j = 1 : Ly
        Coords(counter, :) = [i j];   % NB: These are coordinates of the 2D lattice, (x,y), not in matrix form. Matrix ==> (y,x)
        counter = counter + 1;
    end
end


% Now determine the Hamiltonian (@@@ Only hopping for now; interaction later)
dimCSpace = size(LinConfigs, 1);
dimFSpace = size(FusionConfigs, 1);
dim = dimCSpace*dimFSpace;
H = sparse(dim, dim);


% run thru all the configurations to build Hamiltonian matrix
for k = 1 : dimFSpace
    for k1 = 1 : dimFSpace
        % select the fusion basis
        C = FusionConfigs(k, :);
        C1 = FusionConfigs(k1, :);

        % run over positional configuration basis
        for j =  1 : dimCSpace
            LC = LinConfigs(j, :);

            % ================== For hopping only ==================
            % find the new configurations that LC goes to under the action of the hopping Hamiltonian term
            [NewLinConfigs, ParticleOldNum, ParticleNewNum, ...
                DirectionMoved, PathInfo] = ApplyHoppingOperator(LC);

            % index the output configs
            for m = 1 : size(NewLinConfigs,1)
                LC1 = NewLinConfigs(m, :);
                ni = ParticleOldNum(m,1);
                nf = ParticleNewNum(m, 1);
                axis = DirectionMoved(m, 1); direc = DirectionMoved(m, 2);
                numPatAbove = PathInfo(m, 1); numPatBelow  = PathInfo(m, 2);
                % numPatAbove (numPatBelow) refers to the number of particles above
                % and below the hopping particle on the x-axis which may have
                % nontrivial braiding amplitude.

                j1 = LinearIndexHCB(LC1, L);   % the index LC1 corresponds to
                B_op = [a, ni, numPatAbove, numPatBelow, nf];
                bAmp = ComputingBraidAmplitudeOBC(C1, B_op, C);

                % the indices in Hamiltonian H
                i = (j-1)*dimFSpace + k;
                i1 = (j1-1)*dimFSpace + k1;

                if (axis==1)  % hopping along x axis
                    H(i1,i) = -tx*bAmp;
                end

                if (axis==2)     % hopping along y axis
                    H(i1, i) = -ty*bAmp;
                end
            end
           % ========================================================

            % ============== Interaction part of the Hamiltonian =========
            % ----
        end
    end
end


% compute spectra and other things
H
E = eig(full(H))
%plot(E)
end


function OccuMat = LinConfigToOccuMat(LinCon)
% function generates the occupation number matrix of the particles
% on the 2D lattice from a given single linear config of the particles.
global Lx Ly N
global Coords

OccuMat = zeros(Ly, Lx);  % initialisation; Ly no. of rows and Lx no. of columns.
for i = 1 : N
    LinPos = LinCon(i) ;   % linear position of particle ith on 2D lattice
    TwoDPos = Coords(LinPos, :);
    x = TwoDPos(1,1); y = TwoDPos(1,2);  % x and y lattice coordinates on the 2D lattice
    OccuMat(y,x) = 1;  % Note the switch (y,x) for the correspoding point in matrix (and not more on the lattice)
end
end


function LinConfig = OccuMatToLinConfig(OccuMat)
LinConfig = find(OccuMat)';   % returns a linearized position configuration of all the N particles.
end



function [NewLinConfigs, ParticleOldNum, ParticleNewNum, ...
    DirectionMoved, PathInfo] = ApplyHoppingOperator(LC)
% 'LC' is a single linearized position configuration of the particles.
% We apply the horizontal and vertical hopping Hamiltonian to it.

global Lx Ly
global Coords

M = LinConfigToOccuMat(LC);

% New information arrays:
% 'ParticleOldNum' is the number label of the particle 'in focus',
% i.e. considered for hopping, ditto 'ParticleNewNum' for the new identity of the particle.
% 'DirectionMoved' is a two-column array for the spatial direction
% along which the particle moved and the direction moved. +1 for
% positive direction and -1 for negative direction. 1 for x direction, 2
% for y direction.
% 'PathInfo' is also a two-column array for the number of particles
% below and above respectively as the focus particle hops.

NewLinConfigs = []; ParticleOldNum = []; ParticleNewNum = [];
DirectionMoved = []; PathInfo = [];
%

% @@@ The idea is to apply the action of the Hamiltonian as on the physical
% 2D lattice, and save up the data in a matrix but the coordinates have to
% be transposed.

% for each particle in LC:
for i = 1 : size(LC,2)
    ri = LC(1,i);   %
    zi = Coords(ri, :);   % zi is the 2D coordinates of the particle (as on a 2D lattice)
    xi = zi(1,1); yi = zi(1,2);

    % hop along positive x-axis (on lattice)
    xi1 = xi + 1; yi1 = yi;
    if (xi1 <= Lx)
        if (M(yi1, xi1) == 0)
            Mi = M;   % we don't want to change M since we still need it for the other particle's instance

            % Now, perform the hopping
            Mi(yi, xi) = 0;    Mi(yi1, xi1) = 1;  % generate new configuration matrix
            LC1 = OccuMatToLinConfig(Mi);   % new linearised configuration
            li = (xi1 - 1)* Ly + yi1;   % the new linear index of the hopped particle on the 2D lattice
            iNewNum = find(~(LC1-li)); % iNew is the particle's new number

            NewLinConfigs(end+1, :) = LC1;
            DirectionMoved(end+1, :) = [1, +1];
            ParticleOldNum(end+1,1) = i; ParticleNewNum(end+1, 1) = iNewNum;
            PA = M(yi+1:Ly, xi); PB = M(1:yi-1, xi1);   % # Pts above and below the hopping particle.
            if (isempty(PA))
                NumAbove = 0;
            else
               NumAbove = sum(PA);
            end
            if (isempty(PB))
                NumBelow = 0;
            else
               NumBelow = sum(PB);
            end

            PathInfo(end+1, :) = [NumAbove, NumBelow];
        end
    end

    % hop along negative x-axis
    xi1 = xi - 1; yi1 = yi;
    if (xi1 >= 1)
        if (M(yi1, xi1) == 0)
            Mi = M;   % we don't want to change M since we still need it for the other particle's instance

            % Now, perform the hopping
            Mi(yi, xi) = 0;    Mi(yi1, xi1) = 1;  % generate new configuration matrix
            LC1 = OccuMatToLinConfig(Mi);   % new linearised configuration
            li = (xi1 - 1)* Ly + yi1;   % the new linear index of the hopped particle on the 2D lattice
            iNewNum = find(~(LC1-li)); % iNew is the particle's new number

            NewLinConfigs(end+1, :) = LC1;
            DirectionMoved(end+1, :) = [1, -1];
            ParticleOldNum(end+1,1) = i; ParticleNewNum(end+1, 1) = iNewNum;
            PA = M(yi+1:Ly, xi1); PB = M(1:yi-1, xi);   % # Pts above and below the hopping particle.
            if (isempty(PA))
                NumAbove = 0;
            else
               NumAbove = sum(PA);
            end
            if (isempty(PB))
                NumBelow = 0;
            else
               NumBelow = sum(PB);
            end
            PathInfo(end+1, :) = [NumAbove, NumBelow];
        end
    end

    % hop along positive y-axis
    xi1 = xi; yi1 = yi + 1;
    if (yi1 <= Ly)
        if (M(yi1, xi1) == 0)
            Mi = M;   % we don't want to change M since we still need it for the other particle's instance

            % Now, perform the hopping
            Mi(yi, xi) = 0;    Mi(yi1, xi1) = 1;  % generate new configuration matrix
            LC1 = OccuMatToLinConfig(Mi);   % new linearised configuration
            li = (xi1 - 1)* Ly + yi1;   % the new linear index of the hopped particle on the 2D lattice
            iNewNum = find(~(LC1-li)); % iNew is the particle's new number

            NewLinConfigs(end+1, :) = LC1;
            DirectionMoved(end+1, :) = [2, +1];
            ParticleOldNum(end+1,1) = i; ParticleNewNum(end+1, 1) = iNewNum;
            NumAbove = 0; NumBelow = 0;   % No braiding for hopping along the y direction (in my chose zig-zag ordering)
            PathInfo(end+1, :) = [NumAbove, NumBelow];
        end
    end


    % hop along negative y-axis
    xi1 = xi; yi1 = yi - 1;
    if (yi1 >= 1)
        if (M(yi1, xi1) == 0)
            Mi = M;   % we don't want to change M since we still need it for the other particle's instance

            % Now, perform the hopping
            Mi(yi, xi) = 0;    Mi(yi1, xi1) = 1;  % generate new configuration matrix
            LC1 = OccuMatToLinConfig(Mi);   % new linearised configuration
            li = (xi1 - 1)* Ly + yi1;   % the new linear index of the hopped particle on the 2D lattice
            iNewNum = find(~(LC1-li)); % iNew is the particle's new number

            NewLinConfigs(end+1, :) = LC1;
            DirectionMoved(end+1, :) = [2, -1];
            ParticleOldNum(end+1,1) = i; ParticleNewNum(end+1, 1) = iNewNum;
            NumAbove = 0; NumBelow = 0;   % No braiding for hopping along the y direction (in my chose zig-zag ordering)
            PathInfo(end+1, :) = [NumAbove, NumBelow];
        end
    end
end

end
function HCAnyonsED2DLatticeOBC_param()
% Parameterised version of HCAnyonsED2DLatticeOBC that respects pre-set variables
% If WhichAnyon, N, Lx, Ly, tx, ty are not defined, default values are used.

global WhichAnyon
global Lx Ly N

if ~exist('WhichAnyon','var')
    WhichAnyon = 'HCB';
end
if ~exist('N','var')
    N = 2;
end
if ~exist('Lx','var')
    Lx = 2; Ly = 2;  % default dimension of the lattice
end
if ~exist('tx','var')
    tx = 1; ty = 1; % hopping amplitude defaults
end

switch WhichAnyon
    case 'Ising'
        a= 0.5;   % anyon charge on the fusion space
        c0 = 0; c = 0; % trivial left boundary charge, trivial total charge

    case 'Fibonacci'
        a=1;
        c0 = 1; c = 1;

    case 'HCB'
        a = 1; c0 = 0; c = sum(ones(1, N));

    case 'Fermion'
        a = 1; c0 = 0; c = sum(ones(1, N));

    otherwise
        disp('Sorry, model not yet supported')

end


% generate all the position configurations of the N particles on the
% linearized 2D lattice.
LinConfigs = GeneratePositionConfigsOn1DLatticeHCB(N, Lx*Ly);

% Generate the basis of fusion space; c0 is the left boundary charge, a is
% the anyon charge 'generator' on chain of N anyons, c is the final charge
% outcome.
FusionConfigs = GenerateFusionBasis(c0, a, N, c);


% generate the 2D coordinates corresponding to the linear position of the
% lattice points on the 2D lattice.
global Coords
L = Lx*Ly;
Coords = zeros(L,2);
counter = 1;
for i = 1 : Lx
    for j = 1 : Ly
        Coords(counter, :) = [i j];
        counter = counter + 1;
    end
end


% Now determine the Hamiltonian (@@@ Only hopping for now; interaction later)
dimCSpace = size(LinConfigs, 1);
dimFSpace = size(FusionConfigs, 1);
dim = dimCSpace*dimFSpace;
H = sparse(dim, dim);


% run thru all the configurations to build Hamiltonian matrix
for k = 1 : dimFSpace
    for k1 = 1 : dimFSpace
        % select the fusion basis
        C = FusionConfigs(k, :);
        C1 = FusionConfigs(k1, :);

        % run over positional configuration basis
        for j =  1 : dimCSpace
            LC = LinConfigs(j, :);

            % ================== For hopping only ==================
            % find the new configurations that LC goes to under the action of the hopping Hamiltonian term
            [NewLinConfigs, ParticleOldNum, ParticleNewNum, ...
                DirectionMoved, PathInfo] = ApplyHoppingOperator(LC);

            % index the output configs
            for m = 1 : size(NewLinConfigs,1)
                LC1 = NewLinConfigs(m, :);
                ni = ParticleOldNum(m,1);
                nf = ParticleNewNum(m, 1);
                axis = DirectionMoved(m, 1); direc = DirectionMoved(m, 2);
                numPatAbove = PathInfo(m, 1); numPatBelow  = PathInfo(m, 2);

                j1 = LinearIndexHCB(LC1, L);   % the index LC1 corresponds to
                B_op = [a, ni, numPatAbove, numPatBelow, nf];
                bAmp = ComputingBraidAmplitudeOBC(C1, B_op, C);

                % the indices in Hamiltonian H
                i = (j-1)*dimFSpace + k;
                i1 = (j1-1)*dimFSpace + k1;

                if (axis==1)  % hopping along x axis
                    H(i1,i) = -tx*bAmp;
                end

                if (axis==2)     % hopping along y axis
                    H(i1, i) = -ty*bAmp;
                end
            end
           % ========================================================

            % ============== Interaction part of the Hamiltonian =========
            % ----
        end
    end
end


% compute spectra and other things
H
E = eig(full(H))
end
