% Code returns the components of the F-matrix for the F-move
% Babatunde Ayeni.
% Macquarie University. 22/03/2014.
% rewritten : 20/09/2015.

function pf = F(aa,bb,cc,dd,ee,ff)
%================= Description of code ==================
% function determines the F-move coefficients when
% anyons aa bb and cc are fusing into dd while ee and ff are the
% in-between fusion outcome with charge e when fusing in
% the 'standard' basis(i.e from left to right) and charge f
% when fusing from right to left.
%========================================================

global WhichAnyon    % the anyon model

switch WhichAnyon
    case 'Ising'
        pf = 0.0;  % initial value
        if([aa bb cc dd]==[0.5 0.5 0.5 0.5])
            p = 1.0/sqrt(2.0);
            if(ee==0&&ff==0 || ee==0&&ff==1 || ee==1&&ff==0)
                pf=p;
            elseif([ee ff]==[1 1])
                pf=-p;
            end
            
        elseif([aa bb cc dd]==[0.5 1 0.5 1])
            if([ee ff]==[0.5 0.5])
                pf=-1;
            end
        elseif([aa bb cc dd]==[1 0.5 1 0.5])
            if([ee ff]==[0.5 0.5])
                pf=-1;
            end
        else
            % the remaining F-move coefficents can be computed using isCompatible
            % isCompatible returns 1 if charges are compatible, 0 otherwise
            pf = isSplittingVertex(ee,aa,bb);
            pf = pf*isSplittingVertex(ff,bb,cc);
            pf = pf*isSplittingVertex(dd,ee,cc);
            pf = pf*isSplittingVertex(dd,aa,ff);
        end  % if
        
    case 'Fibonacci'
        pf = 0.0; 
        p = (1.0+sqrt(5.0))/2.0; % golden mean
        if([aa bb cc dd]==[1 1 1 1])
            if([ee ff]==[0 0])
                pf=1.0/p;
            elseif(ee==0&&ff==1 || ee==1&&ff==0)
                pf=1.0/sqrt(p);
            elseif([ee ff]==[1 1])
                pf=-1.0/p;
            end
        else
            pf = isSplittingVertex(ee,aa,bb);  % pf0=1 if a and b fuse into e, pf=0 otherwise
            pf = pf*isSplittingVertex(ff,bb,cc);
            pf = pf*isSplittingVertex(dd,ee,cc);
            pf = pf*isSplittingVertex(dd,aa,ff);
        end
        
        
    case 'HCB'
        pf=isSplittingVertex(ee,aa,bb)*isSplittingVertex(dd,ee,cc)*isSplittingVertex(ff,bb,cc)*isSplittingVertex(dd,aa,ff);
        
        
    case 'Fermion'
        pf=isSplittingVertex(ee,aa,bb)*isSplittingVertex(dd,ee,cc)*isSplittingVertex(ff,bb,cc)*isSplittingVertex(dd,aa,ff);
    
                
    case 'HCIsing'
        % get the anyonic  and abelian charges
        a=aa(1,1); za=aa(1,2);  b=bb(1,1); zb=bb(1,2);  c=cc(1,1); zc=cc(1,2);  d=dd(1,1); zd=dd(1,2);
        e=ee(1,1); ze=ee(1,2);  f=ff(1,1); zf=ff(1,2);
        % compute F-move factor for anyonic and abelian charge
        % check if all charges are compatible
        pf=0.0;
        if(isSplittingVertex(ee, aa, bb) && isSplittingVertex(ff, bb, cc)...
           && isSplittingVertex(dd, ee, cc) && isSplittingVertex(dd, aa,ff))
            pf=1;
        end
        
        % compute nontrivial anyonic F-move phase factor
        ppf=1.0;
        if([a b c d]==[0.5 0.5 0.5 0.5])
            p = 1.0/sqrt(2.0);
            if(e==0&&f==0 || e==0&&f==1 || e==1&&f==0)
                ppf=p;
            elseif([e f]==[1 1])
                ppf=-p;
            end
        elseif([a b c d]==[0.5 1 0.5 1])
            if([e f]==[0.5 0.5])
                ppf=-1;
            end
        elseif([a b c d]==[1 0.5 1 0.5])
            if([e f]==[0.5 0.5])
                ppf=-1;
            end
        end  % if
        pf=pf*ppf;

        
    case 'HCFib'
        % get the anyonic  and abelian charges
        a=aa(1,1); za=aa(1,2);  b=bb(1,1); zb=bb(1,2);  c=cc(1,1); zc=cc(1,2);  d=dd(1,1); zd=dd(1,2);
        e=ee(1,1); ze=ee(1,2);  f=ff(1,1); zf=ff(1,2);
        % compute F-move factor for anyonic and abelian charge
        % check if all charges are compatible
        pf=0.0;
        if(isSplittingVertex(ee,aa,bb) && isSplittingVertex(ff,bb,cc) && isSplittingVertex(dd,ee,cc) && ...
                isSplittingVertex(dd,aa,ff))
            pf=1;
        end
        % compute nontrivial anyonic F-move phase factor
        ppf=1.0;
        p = (1.0+sqrt(5.0))/2.0; % golden mean
        if([a b c d]==[1 1 1 1])
            if([e f]==[0 0])
                ppf=1.0/p;
            elseif(e==0&&f==1 || e==1&&f==0)
                ppf=1.0/sqrt(p);
            elseif([e f]==[1 1])
                ppf=-1.0/p;
            end
        end
        pf=pf*ppf;

        
    case 'HCFermion'
       pf=isSplittingVertex(ee,aa,bb)*isSplittingVertex(dd,ee,cc)*...
            isSplittingVertex(ff,bb,cc)*isSplittingVertex(dd,aa,ff);       
        
    otherwise
        disp('Oops! Sorry, anyon model not yet supported')
end   % end switch
end  % end function
