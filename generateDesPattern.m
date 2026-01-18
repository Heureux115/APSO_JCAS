function [PdM, P_refGen, W0] = generateDesPattern(eqDir, desiredDirs, Aq)

M = size(Aq,1);

% Reference steering vector for center mainlobe
[~, idx0] = min(abs(eqDir - mean(desiredDirs)));
W0 = exp(1j*pi*(0:M-1).' * eqDir(idx0));
W0 = W0 / norm(W0);

% Reference pattern
P_refGen = abs(W0' * Aq);

% Desired pattern = giữ mainlobe, loại sidelobe
PdM = zeros(size(P_refGen));

left  = min(find(eqDir >= min(desiredDirs)));
right = max(find(eqDir <= max(desiredDirs)));

PdM(left:right) = P_refGen(left:right);
PdM = PdM / max(PdM);

end
