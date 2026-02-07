function bAmp = ComputingBraidAmplitude(C1, B_op, C)
% function computes the braid amplitude between configuration C1 and C
% when one anyon hops over others on the torus. B_op is the operator content that
% contains the information necessary to compute the braid information

ni=B_op(1,2); nf=B_op(1,5); bdry=B_op(1,6);  % axis=B_op(1,7);
direc=B_op(1,8);

if (ni < nf)      % hopping forward
   
    if(bdry==0)        
        bAmp = ForwardBraidAmplitude(C1, B_op(1,1:5), C);        
    elseif (bdry==1)    % direction of hopping becomes important.        
        bAmp = ForwardBraidAmplitudeBdry(C1, B_op, C);
    end
    
elseif (ni > nf)
    
    % if ni > nf, then the particle actually hops backward to have a new
    % particle number less than before.
    % then make swaps to use Forward braid to compute amplitude
    nt = ni; ni = nf; nf = nt;
    B_op(1,2) = ni; B_op(1,5) = nf;   % now ni<nf in B_op
    
    if (bdry==0)        
        bAmp = conj(ForwardBraidAmplitude(C, B_op(1, 1:5), C1));   % using one of the properties of Dirac notation.        
    elseif (bdry==1 && direc==1)        
        bAmp = conj(ForwardBraidAmplitudeBdry(C, B_op, C1));
    end
    
elseif (ni==nf)
    
    if(bdry==0)        
        bAmp = ForwardBraidAmplitude(C1, B_op(1,1:5), C);        
    elseif (bdry==1)    % direction of hopping becomes important.
        if (direc==-1)
            bAmp = ForwardBraidAmplitudeBdry(C1, B_op, C);
        elseif (direc==1)
            bAmp = conj(ForwardBraidAmplitudeBdry(C, B_op, C1));
        end
    end
end

end


function bAmp = ForwardBraidAmplitude(C1, B_op, C)
% function computes the braid amplitude when a particle hops over other
% anyons ahead on the line. (Non-boundary)
% Inputs have been written more like <C1|B_op|C> where C1 is the bra vector, B
% is the braid operator, and C is the ket vector. B_op, as the operator
% contains every information necessary to determine the actual braid: the
% particle hopping (identified by its number), the number of particles it
% hops over, ka, the number of particles it hops behind, kb, and the new
% number the particle takes.

%  B_op = [Anyon charge, Initial PT num, #Anyons above, #Anyons below, Final PT num]

a = B_op(1,1); ni = B_op(1,2); nf = B_op(1,5);
ka = B_op(1,3); kb = B_op(1,4);

% perform consistency check
if ((nf-ni) ~= (ka+kb))
    error(['The sum of particles above and below hopping particle', ...
        ' is not equal the difference of the particle number'])
end

Np1 = size(C, 2);   % Np1 is N+1, the total no. of elements in C.

bAmp = 0;   % b is the initial braid amplitude.

if (C1(1,1:ni)==C(1,1:ni))
    if (C1(1,nf+1:Np1)==C(1,nf+1:Np1))
        bAmp=1;
        for j = 1 : ka
            a1 = C1(1,ni+j-1); a2=a; a3=a; a4 = C(1,ni+j+1);
            a5 = C(1,ni+j); a6 = C1(1,ni+j);
            bAmp = bAmp*B(a1, a2, a3, a4, a5, a6);
        end
        
        for j = 1 : kb
            a1 = C1(1,ni+ka+j-1); a2=a; a3=a; a4 = C(1,ni+ka+j+1);
            a5 = C(1,ni+ka+j); a6 = C1(1,ni+ka+j);
            bAmp = bAmp*conj(B(a1, a2, a3, a4, a6, a5));
        end
        
    end
end

end


function bAmp = ForwardBraidAmplitudeBdry(C1, B_op, C)
% This computes the braid amplitude for hopping (and braiding) past the
% boundary along both axis.

global PT

a = B_op(1,1); N = size(C,2)-1;
axis = B_op(1,7);

if(axis==1)     % hopping across the boundary on the X axis
    % First, generate the fusion basis
    FusionConfigs = [];
    for k = 1 : size(PT,2)
        c0 = PT(1,k); c = PT(1,k);   % i.e. c0 is set equal to c (i.e. c_N)
        FC = GenerateFusionBasis(c0, a, N, c);
        [nrowsFC, ncolsFC] = size(FC);
        [nrows,~] = size(FusionConfigs);
        FusionConfigs(nrows+1:nrows+nrowsFC, 1:ncolsFC) = FC;
    end
    
    % Now, compute the amplitude
    bAmp = 0;
    for i = 1 : size(FusionConfigs, 1)
        for j = 1 : size(FusionConfigs, 1)
            C11 = FusionConfigs(i, :); C111 = FusionConfigs(j, :);  % C11 is 'C prime prime', etc.
            q1 = LoopBasisTransformAmplitude(C, C11, a);
            q2 = conj(LoopBasisTransformAmplitude(C1, C111, a));
            th = ForwardBraidAmplitudeOfConjugateAxisAndLoop(C111, B_op, C11);
            % th is 'transverse hopping', i.e. hopping across boundary on X
            % axis while the loop basis is along the Y axis
            bAmp = bAmp + th*q1*q2;
        end
    end
    
    
elseif (axis==2)
    % hopping across the boundary on the Y axis
    bAmp = ForwardBraidAmplitudeOfConjugateAxisAndLoop(C1, B_op, C);
end

end


function bAmp = ForwardBraidAmplitudeOfConjugateAxisAndLoop(C1, B_op, C)
% 'Conjugate Axis and Loop' means the direction of hopping of the hopping
% particle and the homological loop basis are perpendicular to one another.
% So, if the loop is the Y-cycle, then the hopping is along the X-circle,
% and vice versa.

a = B_op(1,1); ni = B_op(1,2); nf = B_op(1,5);
ka = B_op(1,3); kb = B_op(1,4);

% perform consistency check
if ((nf-ni) ~= (ka+kb))
    error(['The sum of particles above and below hopping particle', ...
        ' is not equal the difference of the particle number'])
end

Np1 = size(C, 2);   % Np1 is N+1, the total no. of elements in C.

bAmp = 0;   % b is the initial braid amplitude.

if (C1(1,1:ni)==C(1,1:ni))
    if (C1(1,nf+1:Np1)==C(1,nf+1:Np1))
        bAmp=1;
        for j = 1 : kb
            a1 = C1(1,ni+j-1); a2=a; a3=a; a4 = C(1,ni+j+1);
            a5 = C(1,ni+j); a6 = C1(1,ni+j);
            bAmp = bAmp*conj(B(a1, a2, a3, a4, a6, a5));
        end
        e = C(1, ni+kb+1); ec = ConjugateCharge(e);
        f = C1(1,ni+kb); fc = ConjugateCharge(f);
        bAmp = bAmp*R(a, ec, fc)*R(ec, a, fc);
    end
end

end


function amp = LoopBasisTransformAmplitude(C, C1, a)
% function computes the amplitude for transforming from the X-cycle to the
% Y-cycle, i.e. between the two distinct homological cycles. The tuple C
% contains the fusion outcome of the X-loop basis, while tuple C1 contains
% the fusion outcome of the Y-loop basis in the type B1 fusion basis.
% 'a' is the anyon charge on any occupied site, and N is the total number
% anyons on the leaves of the fusion tree.

global PT

N = size(C,2) - 1;   % since C or C1 is of size N+1.

% First, we get the list of fusion outcomes of the N anyons in the type B2
% basis.
FusionConfigs = [];
for k = 1 : size(PT,2)
    c1 = a;  c = PT(1,k);   % i.e. c0 is set equal to c (i.e. c_N)
    FC = GenerateFusionBasis(c1, a, N-1, c);
    if (size(FC,2)==1)
        [nrowsFC, ncolsFC] = size(FC(:,1));
        [nrows,~] = size(FusionConfigs);
        FusionConfigs(nrows+1:nrows+nrowsFC, 1:ncolsFC) = FC(:,1);
    elseif (size(FC,2)>=2)
        [nrowsFC, ncolsFC] = size(FC(:,2:end));
        [nrows,~] = size(FusionConfigs);
        FusionConfigs(nrows+1:nrows+nrowsFC, 1:ncolsFC) = FC(:, 2:end);
    end
end

amp = 0;
cN = C(end); cN1 = C1(end);  % NB: C = (cN, c1, c2, ..., cN), same for C1.
for j = 1 : size(FusionConfigs, 1)
    C_ = FusionConfigs(j, :);
    c_Nm1 = C_(end);  % Nm1 means N 'minus' 1, i.e. N-1
    fAmp = GlobalFMoveAmplitude(C, C_, a);
    fIAmp = conj(GlobalFMoveAmplitude(C1, C_, a));  % this is 'global F-move'
    s = GeneralisedSMatrix(cN, cN1, c_Nm1);
    amp = amp + fAmp*s*fIAmp;
end

end



function amp = GlobalFMoveAmplitude(C, C_, a)
% function computes the amplitude of doing a globale F-move from type B1
% basis to type B2 basis for fusion tree with periodic boundary condition.
% 'a' is the uniform charge on the leaves of the fusion tree

amp = 1;  % initial

% C contains N+1 elements C = (cN, c1, c2, ..., cN), and C_ contains
% N-1 elements C_ = (c_1, c_2, ..., c_{N-1}).

% Shrink C down to N components.
C = C(2:end); N = size(C,2);
if (N==1)
    cN = C(end); c1 = C(1); c2 = c1; c_1 = C_(1);
    a1 = a; a2=0;   
elseif (N>=2)
    cN = C(end); c1 = C(1); c2 = C(2); c_1 = C_(1);
    a1=a; a2=a; 
end

amp = amp*F(cN, a1, a2, c2, c1, c_1);
for j = 1 : N-2
    c_j = C_(j); cjp2 = C(j+2); cjp1 = C(j+1); c_jp1 = C_(j+1);   % cjp2 means c_{j+2}, etc.
    amp = amp*F(cN, c_j, a, cjp2, cjp1, c_jp1);
end
end
