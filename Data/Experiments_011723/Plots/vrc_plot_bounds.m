cmax_r = max(1e6*rs(:)+1e6*sqrt(var_rs(:)));
cmin_r = min(1e6*rs(:)-1e6*sqrt(var_rs(:)));
clim([cmin_r cmax_r])

cmax_v = max(vs(:)+sqrt(var_vs(:)));
cmin_v = min(vs(:)-sqrt(var_vs(:)));
clim([cmin_v cmax_v])

cmax_Cbc = max(1e9*Cbcs(:)+1e9*sqrt(var_Cbcs(:)));
cmin_Cbc = min(1e9*Cbcs(:)-1e9*sqrt(var_Cbcs(:)));
clim([cmin_Cbc cmax_Cbc])