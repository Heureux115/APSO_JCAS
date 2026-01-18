function P = evaluatePhi_AoD(W_ref, beamSet, Aq, rho, phi)

[~, idx] = max(abs(W_ref' * Aq));
a = Aq(:,idx);

wc = beamSet(:,2);
ws = beamSet(:,3);

wt = sqrt(rho)*wc + sqrt(1-rho)*exp(1j*phi)*ws;

P = abs(wt' * a)^2;

end
