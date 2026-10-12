function l = LinearIndexHCB(LC, L)
% functions maps the given positional configuration into an integer index,
% started from 1 to the last possible configuration, i.e. the dimension of
% the position vector space.

% LC is a single linear configuration
% L is the length of the linearized 1-D lattice

N = size(LC,2);

l = 0;  % initial value of length
for i = 1 : N
    if (i==1 && N>1)
        for k1 = 1 : LC(i)-1
            l = l + FuncDExp(k1, 1);
        end
        
    elseif (i==N)
        if (N>1)
            l = l + (LC(N) - LC(N-1));
        else
            l = l + LC(N);  % the exception (if N=1), i.e. one particle case
        end
        
    else
        for ki = LC(i-1)+1 : LC(i)-1
            l = l + FuncDExp(ki, i);
        end
    end
end

    function val = FuncDExp(k1, m)
        val = 0;
        if (m==N)
            val = 1;   % return value
        else
            for j2 = k1+1 : L-N+1+m
                val = val + FuncDExp(j2, m+1);
            end
        end
    end

end