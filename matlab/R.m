function pf=R(a,b,c)
% Direct braid matrix coefficients for the charges without degeneracies. 
%=========================================================
%================ Description of code ====================
% function computes the braid matrix(the R- matrix)
% when exchanging two anyons that has a direct fusion
% channel. a and b fuse into c. pf is the return value
% which is a (complex) phase factor. a and b will be specified.
%=========================================================
global WhichAnyon   % anyon model

switch WhichAnyon
    case 'Ising'
        if(isSplittingVertex(c,a,b))  % check if charges a,b and c are compatible.
            if([a b c]==[0.5, 0.5, 0])  %(sigma,sigma -> vaccum)
                pf=exp(-1i*pi/8.0);
            elseif([a b c]==[0.5, 0.5, 1])    %(sigma,sigma -> psi(fermion))
                pf=exp(1i*3*pi/8.0);
            elseif([a b c]==[0.5, 1, 0.5])  % (sigma,psi -> sigma)
                pf = exp(-1i*pi/2.0);
            elseif([a b c]==[1, 0.5, 0.5])
                pf=exp(-1i*pi/2.0);
            elseif([a b c]==[1,1,0])    % (psi,psi -> vaccum)
                pf = -1;
            else % every other case must have trivial factors
                pf = 1;
            end  % endif
        else  % charges are not compatible and hence cannot be braided.
            pf =0;
        end   % if
        
    case 'Fibonacci'
        if(isSplittingVertex(c,a,b))  % charges a,b and c are compatible.
            % check for exchange factor
            if([a b c]==[1 1 0])
                pf=exp(-1i*4.0*pi/5.0);
            elseif([a b c]==[1 1 1])
                pf=exp(1i*3.0*pi/5.0);
            else
                pf=1.0;
            end
        else
            pf = 0.0;
        end
        
    case 'HCB' % could be used for z2(fermions) by setting pf=-1 for [1 1 0]
        if(isSplittingVertex(c,a,b))
            pf=1;
        else
            pf=0;
        end
        
        
    case 'Fermion'
       if(isSplittingVertex(c,a,b))
         if([a, b, c]==[1, 1, 0])
           pf=-1;
         else
           pf=1;       
         end
       end
        
        
    case 'HCIsing'
        % get the anyonic  and abelian charges
        aa=a(1,1); za=a(1,2);  bb=b(1,1); zb=b(1,2);  cc=c(1,1); zc=c(1,2);
        if(isSplittingVertex(c,a,b))   % if the composite charge is compatible
            % get the braid factor of anyonic charge
            if([aa bb cc]==[0.5, 0.5, 0])  %(sigma,sigma -> vaccum)
                pf=exp(-1i*pi/8.0);
            elseif([aa bb cc]==[0.5, 0.5, 1])    %(sigma,sigma -> psi(fermion))
                pf=exp(1i*3*pi/8.0);
            elseif([aa bb cc]==[0.5, 1, 0.5])  % (sigma,psi -> sigma)
                pf = exp(-1i*pi/2.0);
            elseif([aa bb cc]==[1, 0.5, 0.5])
                pf=exp(-1i*pi/2.0);
            elseif([aa bb cc]==[1,1,0])    % (psi,psi -> vaccum)
                pf = -1;
            else % every other case must have trivial factors
                pf = 1;
            end  % endif
        else
            pf=0.0;
        end
        
    case 'HCFib'
        % get the anyonic  and abelian charges
        aa=a(1,1); za=a(1,2);  bb=b(1,1); zb=b(1,2);  cc=c(1,1); zc=c(1,2);
        if(isSplittingVertex(c,a,b))   % if the composite charge is compatible
            % get the braid factor of anyonic charge
            if([aa bb cc]==[1 1 0])
                pf=exp(-1i*4.0*pi/5.0);
            elseif([aa bb cc]==[1 1 1])
                pf=exp(1i*3.0*pi/5.0);
            else
                pf=1.0;
            end
        else
            pf = 0.0;
        end
        
        
    case 'HCFermion'
        % get the topological charges
        aa = a(1,1); za=a(1,2); bb=b(1,1); zb=b(1,2); cc=c(1,1); zc=c(1,2);
        if(isSplittingVertex(c,a,b))
          if([aa bb cc]==[1 1 0])
              pf=-1.0;
          else
              pf=1.0;
          end
        else
            pf=0.0;
        end
        
    otherwise
        disp('Oops! Anyon model not supported yet')
end  % switch
end   % function
