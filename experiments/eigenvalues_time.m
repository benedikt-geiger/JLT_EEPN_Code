M = 10000;
D = triu(ones(M));
H = [D, zeros(M); zeros(1,M), zeros(1,M); zeros(M), D.'];
A = H.'*H;
lambda = eig(A);