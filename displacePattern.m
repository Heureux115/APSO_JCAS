function W_dd = displacePattern(W, delta, M)
n = (0:M-1).';
phaseShift = exp(1j * pi * n * delta);
W_dd = W .* phaseShift;
end
