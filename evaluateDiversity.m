function div = evaluateDiversity(pos, gbest)
% diversity = average Euclidean distance to gbest
N = size(pos,1);
d = zeros(N,1);
for i = 1:N
    d(i) = norm(pos(i,:) - gbest);
end
div = sum(d) / (N * sqrt(size(pos,2)));
end
