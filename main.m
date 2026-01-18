clear all; close all; clc;

%% ====================== System parameters ================================
M  = 12;
K  = 721;
eqDir = linspace(-1.5, 1.5, K);

Aq = zeros(M,K);
for k = 1:K
    Aq(:,k) = exp(1j*pi*(0:M-1).' * eqDir(k));
end

%% ====================== Desired Pattern =================================
desiredDirs = sin(linspace(-0.1,0.1,21));
[PdM, ~, W0] = generateDesPattern(eqDir, desiredDirs, Aq);

alpha = find(PdM > 0);

%% ====================== PSO Optimization ================================
disp("Running PSO optimization...");
W_ref = pso_beam_adaptive(Aq, PdM, alpha, 40, 200);

figure;
plot(eqDir, 20*log10(abs(W_ref' * Aq)));
title("Figure 1 (New): PSO Optimized Beam");
xlabel("\theta"); ylabel("|A(\theta)| (dB)"); grid on;

%% ====================== Multibeam (Figure 3) ============================
delta = 0.2;
shiftAngles = -delta:delta:delta;
beamSet = [];

for d = shiftAngles
    beamSet = [beamSet displacePattern(W_ref, d, M)];
end

figure; hold on;
for i = 1:size(beamSet,2)
    plot(eqDir, 20*log10(abs(beamSet(:,i)' * Aq)));
end
title("Figure 3 (New): Displaced Multibeams");
xlabel("\theta"); ylabel("|A(\theta)| (dB)"); grid on;

%% ====================== Figure 4: φ optimization =======================
rho = 0.5;
phis = -pi:pi/180:pi;

Pow_H = zeros(size(phis));
Pow_AoD = zeros(size(phis));

for k = 1:length(phis)
    Pow_H(k)   = evaluatePhi_H(W_ref, beamSet, Aq, rho, phis(k));
    Pow_AoD(k) = evaluatePhi_AoD(W_ref, beamSet, Aq, rho, phis(k));
end

figure; hold on;
plot(rad2deg(phis), Pow_H, 'r','LineWidth',2);
plot(rad2deg(phis), Pow_AoD,'b--','LineWidth',2);
grid on;
title("Figure 4 (New): Power vs φ");
xlabel("\phi (deg)"); ylabel("Normalized Power");
legend("H-known","AoD-known");

%% ====================== Figure 5: Mean Power ============================
rhos = 0.1:0.1:1;

for i = 1:length(rhos)
    meanPow_H(i)   = evaluateMeanPower(W_ref, beamSet, Aq, rhos(i), "H");
    meanPow_AoD(i) = evaluateMeanPower(W_ref, beamSet, Aq, rhos(i), "AoD");
    meanPow_0(i)   = evaluateMeanPower(W_ref, beamSet, Aq, rhos(i), 0);
end

figure; hold on;
plot(rhos, meanPow_H, 'r','LineWidth',2);
plot(rhos, meanPow_AoD,'b','LineWidth',2);
plot(rhos, meanPow_0,'c','LineWidth',2);
grid on;
title("Figure 5 (New): Mean Received Power vs ρ");
xlabel("\rho"); ylabel("Normalized Mean Power");
legend("Optimal φ (H-known)","Optimal φ (AoD-known)","φ = 0");

%% ====================== Figure 6: Quantization =========================
bits = [2,4];

for b = bits
    wq = BF_quantize(W_ref, b);
    
    figure; hold on;
    plot(eqDir, 20*log10(abs(W_ref' * Aq)), 'r');
    plot(eqDir, 20*log10(abs(wq' * Aq)), 'b--');
    grid on;
    title(sprintf("Figure 6 (New): %d-bit Quantization", b));
    xlabel("\theta (rad)"); ylabel("BF pattern (dB)");
    legend("Original","Quantized");
end
