function results = run_isac_results(outputDir, makeFigures)

if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(fileparts(mfilename('fullpath')), 'results');
end
if nargin < 2, makeFigures = true; end
if ~exist(outputDir, 'dir'), mkdir(outputDir); end

%% Prescribed inputs: Table 3, Sections 6.1-6.3
alpha = [0 0.2 0.4 0.6 0.8 1];
Rcomm = 9; % bit/s/Hz
R = [9 6.9 5.7 4.3 2.6 0.9; ...
     9 7.5 6.4 5.1 3.6 1.5; ...
     9 8.1 7.2 5.9 4.5 2.2; ...
     9 7.8 6.8 5.6 4.2 1.8];
names = {'Profile A','Profile B','Profile C','Profile D'};
colors = [1 .50 0; 0 .55 .18; .85 .08 .08; .10 .10 .10];
markers = {'s','^','d','*'};
deltaR = Rcomm - R;
L = deltaR / Rcomm; % fraction, NOT percent
Lw = trapz(alpha, L, 2);
Lmax = max(L, [], 2);
eta = -bsxfun(@rdivide, diff(R,1,2), diff(alpha));
alphaMid = (alpha(1:end-1) + alpha(2:end))/2;
assert(all(all(diff(R,1,2) <= 0)));
assert(max(abs(Lw-[.456666666666667;.381111111111111; ...
    .304444444444444;.337777777777778])) < 1e-12);
assert(max(abs(Lmax-[.9;5/6;6.8/9;.8])) < 1e-12);
write_csv(fullfile(outputDir,'Table3_prescribed_rates.csv'), ...
    {'alpha','Rcomm','Profile_A','Profile_B','Profile_C','Profile_D'}, ...
    [alpha(:), Rcomm*ones(numel(alpha),1), R.']);
write_csv(fullfile(outputDir,'absolute_losses.csv'), ...
    {'alpha','Profile_A','Profile_B','Profile_C','Profile_D'},[alpha(:),deltaR.']);
write_csv(fullfile(outputDir,'normalized_losses_fraction.csv'), ...
    {'alpha','Profile_A','Profile_B','Profile_C','Profile_D'},[alpha(:),L.']);
write_csv(fullfile(outputDir,'interval_sensitivity.csv'), ...
    {'alpha_left','alpha_right','Profile_A','Profile_B','Profile_C','Profile_D'}, ...
    [alpha(1:end-1).',alpha(2:end).',eta.']);
fid = fopen(fullfile(outputDir,'Table4_aggregate_losses.csv'),'w');
assert(fid>=0, 'Cannot write Table 4.');
fprintf(fid,'Profile,Lw_fraction,Lmax_fraction\n');
for j=1:4, fprintf(fid,'%s,%.12g,%.12g\n',names{j},Lw(j),Lmax(j)); end
fclose(fid);

%% CRB-MSE calibration: Eqs. (51)-(52), Figure 5
% Scalar angular error; all angles consistently expressed in degrees.
epsilonDeg = 1;
Ptarget = 0.95;
Ploc = sort(unique([linspace(.50,.99,201), Ptarget]));
varianceThreshold = epsilonDeg^2 ./ (2*erfinv(Ploc).^2);
variance95 = epsilonDeg^2/(2*erfinv(Ptarget)^2);
assert(abs(variance95-.2603177716) < 1e-8);
% Equality below is an ASSUMPTION of unbiased efficient estimation.
CRB = varianceThreshold;
MSEefficient = CRB;
write_csv(fullfile(outputDir,'Fig5_CRB_MSE_calibration.csv'), ...
    {'Ploc','CRB_deg2','MSE_efficient_deg2'}, ...
    [Ploc(:),CRB(:),MSEefficient(:)]);

%% Target RCS: Eqs. (53)-(60), Figure 6
p.Pt_W = 20;
p.Gt_dBi = 20; p.Gr_dBi = 20;
p.lambda_m = .01; p.range_m = 115;
p.bandwidth_Hz = 1e6; p.temperature_K = 290;
p.noiseFigure_dB = 5; p.systemLoss_dB = 10;
p.kB = 1.380649e-23;
p.gammaC0 = 511;
p.Rcomm = log2(1+p.gammaC0);
p.kappa = p.Pt_W*10^(p.Gt_dBi/10)*10^(p.Gr_dBi/10)*p.lambda_m^2 / ...
    ((4*pi)^3*p.range_m^4*p.kB*p.temperature_K*p.bandwidth_Hz * ...
     10^(p.noiseFigure_dB/10)*10^(p.systemLoss_dB/10));
alphaDense = linspace(0,1,501);
rcsDBsm = [-10 0 10];
rcsLinear = 10.^(rcsDBsm/10); % square metres
% alpha is affine in sensing SNR expressed in dB, not linear SNR.
gammaReqDB = 15*alphaDense;
gammaReq = 10.^(gammaReqDB/10);
rho = bsxfun(@rdivide, gammaReq, p.kappa*rcsLinear(:));
feasible = rho<=1;
Rrcs = nan(size(rho));
Rrcs(feasible) = log2(1+p.gammaC0*(1-rho(feasible)));
Lrcs = 1-Rrcs/p.Rcomm;
% Infeasible points remain NaN, never clipped or assigned 100% loss.
assert(abs(p.kappa-455.121929123664) < 1e-8);
assert(max(abs(100*Lrcs(:,end)- ...
    [18.9540666324;1.15204034510;.111548930727])) < 1e-8);
write_csv(fullfile(outputDir,'Fig6_RCS_results.csv'), ...
    {'alpha','required_SNR_dB','rho_minus10','rho_0','rho_plus10', ...
     'rate_minus10','rate_0','rate_plus10', ...
     'loss_minus10_fraction','loss_0_fraction','loss_plus10_fraction', ...
     'feasible_minus10','feasible_0','feasible_plus10'}, ...
    [alphaDense(:),gammaReqDB(:),rho.',Rrcs.',Lrcs.',double(feasible.')]);

%% Supplemental: prescribed zero-loss interval, Eqs. (49)-(50)
alpha0 = .4; k = 6;
Rzero = Rcomm-k*max(alphaDense-alpha0,0);
Lzero = 1-Rzero/Rcomm;
assert(all(Lzero(alphaDense<=alpha0)==0));
assert(abs(Lzero(end)-.4)<1e-12);
write_csv(fullfile(outputDir,'supplement_zero_loss.csv'), ...
    {'alpha','prescribed_rate','loss_fraction'},[alphaDense(:),Rzero(:),Lzero(:)]);

%% Supplemental: risk-sensitive weighting, Eqs. (35), (38), (41)
% beta and dense grid are additional reproducible choices, not paper inputs.
betas = [0 2 5];
Ldense = interp1(alpha,L.',alphaDense,'linear').';
weightedLoss = zeros(4,numel(betas));
for b=1:numel(betas)
    weight = exp(betas(b)*alphaDense);
    weight = weight/trapz(alphaDense,weight);
    weightedLoss(:,b) = trapz(alphaDense,bsxfun(@times,Ldense,weight),2);
end
write_csv(fullfile(outputDir,'supplement_weighted_losses.csv'), ...
    {'profile_index_A_to_D','beta0','beta2','beta5'},[(1:4).',weightedLoss]);

%% Store reproducible numerical output even when plotting is disabled
results.alpha = alpha; results.Rcomm = Rcomm; results.R = R;
results.deltaR = deltaR; results.L = L; results.Lw = Lw;
results.Lmax = Lmax; results.intervalSensitivity = eta;
results.calibration.Ploc = Ploc; results.calibration.variance = varianceThreshold;
results.calibration.variance95_deg2 = variance95;
results.rcs.parameters = p; results.rcs.alpha = alphaDense;
results.rcs.rcsDBsm = rcsDBsm; results.rcs.rho = rho;
results.rcs.rate = Rrcs; results.rcs.loss = Lrcs;
results.rcs.feasible = feasible;
results.zeroLoss.rate = Rzero; results.zeroLoss.loss = Lzero;
results.weighting.beta = betas; results.weighting.loss = weightedLoss;
save(fullfile(outputDir,'isac_results.mat'),'results');
fprintf('\nAll numerical assertions passed.\n');
fprintf('Profile       Lw         Lmax\n');
for j=1:4, fprintf('%s     %.6f   %.6f\n',names{j},Lw(j),Lmax(j)); end
fprintf('95%% localization variance threshold: %.10f deg^2\n',variance95);
fprintf('Radar coefficient: %.10f m^-2\n',p.kappa);
fprintf('RCS end losses (%%): %.8f, %.8f, %.8f\n',100*Lrcs(:,end));
if ~makeFigures, return; end

%% Figure 2: sensing-constrained rates from prescribed profiles
f = new_figure(); hold on;
plot(alpha,Rcomm*ones(size(alpha)),'b--o','LineWidth',1.5,'MarkerSize',4);
plot_profiles(alpha,R,names,colors,markers);
xlabel('Normalized sensing level (\alpha)');
ylabel('Communication spectral efficiency (bit/s/Hz)');
legend([{'Communication-only reference'},names],'Location','southwest');
xlim([0 1]); ylim([0 10]); export_figure(f,outputDir,'Fig2_prescribed_rates');

%% Figure 3: absolute losses
f = new_figure(); hold on; plot_profiles(alpha,deltaR,names,colors,markers);
xlabel('Normalized sensing level (\alpha)');
ylabel('Absolute rate loss (bit/s/Hz)');
legend(names,'Location','northwest'); xlim([0 1]); ylim([0 9]);
export_figure(f,outputDir,'Fig3_absolute_losses');

%% Figure 4: fractional loss displayed as percent
f = new_figure(); hold on; plot_profiles(alpha,100*L,names,colors,markers);
xlabel('Normalized sensing level (\alpha)');
ylabel('Normalized communication rate loss (%)');
legend(names,'Location','northwest'); xlim([0 1]); ylim([0 100]);
export_figure(f,outputDir,'Fig4_normalized_losses');

%% Figure 5: overlapping CRB and efficient-estimator MSE
f = new_figure();
semilogy(Ploc,CRB,'b-','LineWidth',1.6); hold on;
samples = unique([1:20:numel(Ploc),numel(Ploc)]);
semilogy(Ploc(samples),MSEefficient(samples),'ro','MarkerSize',5,'LineWidth',1);
xlim([.5 .99]); ylim([1e-3 10]);
plot([.95 .95],[1e-3 variance95],'k--','HandleVisibility','off');
plot([.5 .95],[variance95 variance95],'k--','HandleVisibility','off');
plot(.95,variance95,'ks','MarkerFaceColor','k','HandleVisibility','off');
text(.72,variance95*1.65,sprintf('P_{loc}=0.95, variance=%.4f deg^2',variance95), ...
    'FontSize',9);
xlabel('Localization probability, P_{loc}');
ylabel('Angular error variance (deg^2)');
legend({'CRB (variance lower bound)','MSE (efficient estimator)'}, ...
    'Location','northeast');
export_figure(f,outputDir,'Fig5_CRB_MSE_calibration');

%% Figure 6: shared-power RCS model
f = new_figure(); hold on;
plot(alphaDense,100*Lrcs.','LineWidth',1.7);
xlabel('Normalized sensing level (\alpha), linear in required SNR (dB)');
ylabel('Normalized communication rate loss (%)');
legend({'RCS = -10 dBsm','RCS = 0 dBsm','RCS = +10 dBsm'}, ...
    'Location','northwest'); xlim([0 1]);
export_figure(f,outputDir,'Fig6_RCS_sensitivity');

%% Supplemental figures
f = new_figure();
subplot(2,1,1); plot(alphaDense,Rzero,'b-','LineWidth',1.7); grid on;
xlabel('Normalized sensing level (\alpha)'); ylabel('Rate (bit/s/Hz)');
title('Prescribed zero-loss example; not a physical-system simulation');
subplot(2,1,2); plot(alphaDense,100*Lzero,'r-','LineWidth',1.7); grid on;
xlabel('Normalized sensing level (\alpha)'); ylabel('Normalized loss (%)');
export_figure(f,outputDir,'Supplement_zero_loss');
f = new_figure(); hold on; plot_profiles(alphaMid,eta,names,colors,markers);
xlabel('Sensing-interval midpoint (\alpha)');
ylabel('Interval sensitivity (bit/s/Hz per unit \alpha)');
legend(names,'Location','best');
export_figure(f,outputDir,'Supplement_interval_sensitivity');
f = new_figure(); bar(weightedLoss); grid on;
set(gca,'XTick',1:4,'XTickLabel',names);
ylabel('Weighted normalized loss (fraction)');
legend({'Uniform (\beta=0)','\beta=2','\beta=5'},'Location','northwest');
export_figure(f,outputDir,'Supplement_weighting');
fprintf('Figures and numerical outputs saved to: %s\n',outputDir);
end

function f = new_figure()
f = figure('Color','w','Units','inches','Position',[1 1 6.5 4.5]);
axes('Parent',f); grid on; box on;
set(gca,'FontName','Times New Roman','FontSize',11,'LineWidth',.8);
end

function plot_profiles(x,y,names,colors,markers)
for j=1:size(y,1)
    if j==4, style='--'; else, style='-'; end
    plot(x,y(j,:),'Color',colors(j,:),'LineStyle',style, ...
        'Marker',markers{j},'LineWidth',1.5,'MarkerSize',5, ...
        'DisplayName',names{j});
end
end

function export_figure(f,outDir,stem)
set(f,'PaperPositionMode','auto','Renderer','painters');
savefig(f,fullfile(outDir,[stem '.fig']));
print(f,fullfile(outDir,[stem '.png']),'-dpng','-r600');
print(f,fullfile(outDir,[stem '.pdf']),'-dpdf','-painters','-bestfit');
print(f,fullfile(outDir,[stem '.eps']),'-depsc','-painters');
end

function write_csv(path,header,data)
fid=fopen(path,'w'); assert(fid>=0,'Cannot open output CSV.');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',header{1});
for j=2:numel(header), fprintf(fid,',%s',header{j}); end
fprintf(fid,'\n');
fmt=[repmat('%.12g,',1,size(data,2)-1) '%.12g\n'];
fprintf(fid,fmt,data.');
end
