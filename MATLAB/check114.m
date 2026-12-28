% UCLA Chem 114. Run from the top folder of the extracted MATLAB archive.
% Checks visibility. Calling a function can still require a license.
disp(version)
products = {'Optimization Toolbox','Global Optimization Toolbox', ...
    'Statistics and Machine Learning Toolbox','Deep Learning Toolbox', ...
    'Curve Fitting Toolbox','Signal Processing Toolbox','Wavelet Toolbox'};
cmd = {{'fmincon','optimoptions'}, ...
    {'ga','patternsearch','particleswarm','simulannealbnd','createOptimProblem','GlobalSearch','MultiStart','surrogateopt'}, ...
    {'ttest2','jackknife','ranksum','signrank','kruskalwallis','signtest','friedman','sampsizepwr','nctcdf','anova1','multcompare','tinv','vartestn','plsregress','fitcsvm','confusionmat','perfcurve','fitrensemble','fitrgp','fitrnet','tsne','umap'}, ...
    {'trainnet','minibatchpredict','featureInputLayer','trainingOptions'}, ...
    {'curveFitter','fittype','fit'}, {'pwelch','hann'}, {'wdenoise'}};
for k = 1:numel(products)
    isMissing = cellfun(@(s)isempty(which(s)),cmd{k});
    if any(isMissing)
        fprintf('%s   Missing commands: %s\n',products{k},strjoin(cmd{k}(isMissing),', '))
    else
        fprintf('%s   Commands visible\n',products{k})
    end
end
fuel = false;
for name = {'spectraTable.mat','spectra.mat'}
    file = which(name{1});
    local = fullfile(fileparts(mfilename('fullpath')),'ch21_matlab','fuel_example',name{1});
    if isfile(local), file = local; end
    if ~isempty(file) && all(ismember({'NIR','octane'},who('-file',file)))
        fuel = true; break
    end
end
if ~fuel, disp('Gasoline data not cached. compare21(true) needs internet on first use.'); end
disp('For base MATLAB, try lab21 in ch21_matlab, profiles23 in ch23_matlab, phase25 in ch25_matlab, or assay26 in ch26_matlab.')
