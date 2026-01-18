function phi_opt = opt_phi_AoD(rho, a, wc, ws)

phis = linspace(-pi,pi,720);
P = zeros(size(phis));

for k = 1:length(phis)
    wt = sqrt(rho)*wc + sqrt(1-rho)*exp(1j*phis(k))*ws;
    P(k) = abs(wt' * a)^2;
end

[~, idx] = max(P);
phi_opt = phis(idx);

end
