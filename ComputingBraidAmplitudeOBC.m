function bAmp = ComputingBraidAmplitudeOBC(C1, B_op, C)
% function computes the braid amplitude between configuration C1 and C
% when one anyon hops over others. B_op is the operator content that
% contains the information necessary to compute the braid information

ni=B_op(1,2); nf=B_op(1,5);

if (ni <= nf)      % hopping forward
    bAmp = ForwardBraidAmplitude(C1, B_op, C);
    
elseif (ni > nf)
    
    % if ni > nf, then the particle actually hops backward to have a new
    % particle number less than before.
    % then make swaps to use Forward braid to compute amplitude
    nt = ni; ni = nf; nf = nt;
    B_op(1,2) = ni; B_op(1,5) = nf;   % now ni<nf in B_op
    bAmp = conj(ForwardBraidAmplitude(C, B_op, C1));   % using one of the properties of Dirac notation.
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

