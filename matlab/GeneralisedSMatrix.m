function S = GeneralisedSMatrix(a, b, c)

% a is the charge of the anyon encircling the x-loop, b is the charge of
% the anyon encircling the y-loop, while c is the anyon "sticking out" of
% both loops.
% For the special case of the ordinary S-matrix, c = 0 (i.e. vacuum charge)

global WhichAnyon

PT = ParticleSet(WhichAnyon);   % PT is the particle set
D = TotalQuantumDimension(WhichAnyon);

ac = ConjugateCharge(a); 

S = 0;
for i = 1 : size(PT, 2)
    e = PT(1,i); 
S = S + F(ac,a,b,b,0,e)*R(a,b,e)*R(b,a,e)*conj(F(ac,a,b,b,c,e));
end
S = S*qd(a)*qd(b)/(sqrt(qd(c))*D); 
end