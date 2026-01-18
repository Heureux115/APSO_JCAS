function Pmean = evaluateMeanPower(W_ref, beamSet, Aq, rho, mode)

phis = linspace(-pi,pi,720);
P = zeros(size(phis));

% Dominant direction
[~, idx] = max(abs(W_ref' * Aq));
a = Aq(:, idx);

wc = beamSet(:,2);
ws = beamSet(:,3);

for k = 1:length(phis)
    phi = phis(k);

    if ischar(mode) || isstring(mode)
        if strcmp(mode, "H")
            wt = sqrt(rho)*wc + sqrt(1-rho)*exp(1j*phi)*ws;

        elseif strcmp(mode, "AoD")
            wt = sqrt(rho)*wc + sqrt(1-rho)*exp(1j*phi)*ws;

        else
            error("Unknown mode string input!");
        end

    else
        % mode = 0 → φ = 0
        wt = sqrt(rho)*wc + sqrt(1-rho)*ws;
    end

    P(k) = abs(wt' * a)^2;
end

Pmean = max(P);

end
