function braidAmp = B(a,b,c,d,e,f)
% function computes the braid matrix element of the braiding of two anyons
% which do not have a direct fusion channel. 

% global WhichAnyon    % select anyon model

g = FuseAnyons(b,c); 
braidAmp = 0; 

for k = 1 : size(g,1)
   j = g(k, :) ; 
   braidAmp = braidAmp + F(a, b, c, d, e, j)*R(b,c,j)*conj(F(a,b,c,d,f,j)); 
end

end