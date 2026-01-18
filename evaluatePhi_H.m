function P = evaluatePhi_H(W_ref, beamSet, Aq, rho, phi)

% Dominant AoD from reference beam
[~, idx] = max(abs(W_ref' * Aq));
a = Aq(:, idx);

wc = beamSet(:,2);   % center beam
ws = beamSet(:,3);   % right-shifted beam

wt = sqrt(rho)*wc + sqrt(1-rho)*exp(1j*phi)*ws;

P = abs(wt' * a)^2;
end
