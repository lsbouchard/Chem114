function out = compare21(useFuel)
% compare21 uses simulated vials in base MATLAB. compare21(true) uses
% the MathWorks gasoline example and Statistics and Machine Learning Toolbox.
if nargin==0, useFuel = false; end
if useFuel
    assert(~isempty(which('plsregress')),'Install Statistics and Machine Learning Toolbox.')
    file = fuelFile;
    D = load(file,'NIR','octane');
    X = D.NIR; y = D.octane(:);
    assert(isequal(size(X),[60 401]) && numel(y)==60)
    unit = 'octane rating';
else
    [X,y] = spectra21; X = X(1:60,:); y = y(1:60); unit = 'mM';
end
rng(114,'twister')
outer = mod(randperm(60)'-1,5)+1;
pick = zeros(5,1); z = nan(60,2); H = 1:10;
for k = 1:5
    u = find(outer~=k); v = find(outer==k);
    inner = mod(randperm(48)'-1,4)+1;
    cv = nan(48,numel(H));
    for j = 1:4
        i = u(inner~=j); o = u(inner==j);
        cv(inner==j,:) = path20(X(i,:),y(i),X(o,:),H,useFuel);
    end
    [~,h] = min(mean((cv-y(u)).^2,1)); pick(k) = H(h);
    z(v,1) = mean(y(u));
    z(v,2) = path20(X(u,:),y(u),X(v,:),H(h),useFuel);
end
assert(all(isfinite(z(:))))
rmse = sqrt(mean((z-y).^2));
disp('Chosen counts by outer fold'); disp(pick')
disp(['Outer RMSE, mean then selected PLS, in ' unit]); disp(rmse)
out = struct('counts',pick,'rmse',rmse,'pred',z,'reference',y,'fold',outer,'X',X);
figure; scatter(y,z(:,2),32,outer,'filled'); hold on
plot(xlim,xlim,'k--'); axis equal; xlabel(['Reference (' unit ')'])
ylabel(['Held-out PLS (' unit ')']); title('Color denotes outer fold')
end

function Z = path20(A,b,C,H,useFuel)
% Each column predicts C with a different PLS component count.
Z = zeros(size(C,1),numel(H));
if useFuel
    for j = 1:numel(H)
        [~,~,~,~,beta] = plsregress(A,b,H(j));
        Z(:,j) = [ones(size(C,1),1) C]*beta;
    end
    return
end
% PLS1 with explicit deflation. Never use held-out responses.
C = C-mean(A); A = A-mean(A); yhat = mean(b); b = b-yhat;
for j = 1:max(H)
    w = A'*b; w = w/norm(w);
    t = A*w; p = (A'*t)/(t'*t); q = (t'*b)/(t'*t);
    tc = C*w; yhat = yhat+tc*q;
    if any(H==j), Z(:,H==j) = yhat; end
    A = A-t*p'; C = C-tc*p'; b = b-t*q;
end
end

function file = fuelFile
% MathWorks distributes the measurements with its PLS example.
folder = fullfile(fileparts(mfilename('fullpath')),'fuel_example');
for attempt = 1:2
    for name = {'spectraTable.mat','spectra.mat'}
        for p = {which(name{1}),fullfile(folder,name{1})}
            if isfile(p{1}) && all(ismember({'NIR','octane'},who('-file',p{1})))
                file = p{1}; return
            end
        end
    end
    if attempt==1
        if ~isfolder(folder), mkdir(folder); end
        old = pwd; restore = onCleanup(@()cd(old));
        reason = 'The example did not supply NIR and octane.';
        try
            openExample('stats/plspcrdemo',workDir=folder)
        catch err
            % In batch mode the editor can be absent after a successful download.
            reason = err.message;
        end
        cd(old)
    end
end
error('compare21:fuel','%s\n%s',reason, ...
    'Place spectraTable.mat in ch21_matlab or run compare21 for simulated spectra.')
end
