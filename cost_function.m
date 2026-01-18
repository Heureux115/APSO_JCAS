function f = cost_function(w, Aq, PdM, alpha)
    A = abs(w' * Aq);        % 1 x K
    diff = A(alpha) - PdM(alpha);
    f = sum(diff.^2);
end
