function f=isSplittingVertex(c, a, b)
% function checks if anyonic charges c splits into charges a and b.

% set the initial flag f=0
f=0;

% fuse anyons a and b
dd = FuseAnyons(a,b);
% run thru dd to find c
for t=1:size(dd,1)
    jd = dd(t,:);   % charge
    if(jd==c)
        f=1;  % set f=1 since charge c is found in dd
    end
end

end
