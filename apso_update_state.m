function [state, w] = apso_update_state(div, iter, maxIter)
% Adaptive PSO states from IEEE 2009

% Thresholds (IEEE recommended)
div_low  = 0.1;
div_high = 0.25;

% Determine state
if div < div_low
    state = "converging";
elseif div < div_high
    state = "exploring";
else
    state = "jumping";
end

% Adaptive inertia
w_max = 0.9;
w_min = 0.4;
w = w_max - (w_max - w_min) * (iter / maxIter);
end
