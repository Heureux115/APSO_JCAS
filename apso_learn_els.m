function gbest_new = apso_learn_els(gbest, sigma, phi_min, phi_max)
% ELS mutation from APSO paper

gbest_new = gbest + sigma * randn(size(gbest));

% boundary handling
gbest_new = max(min(gbest_new, phi_max), phi_min);
end
