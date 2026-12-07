function copo_external(inputFile, outputPrefix, method, sourcePath)
    d = load(inputFile);
    previousPath = path; cleanupPath = onCleanup(@() path(previousPath)); %#ok<NASGU>
    previousRng = rng; cleanupRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
    rng(double(d.seed), 'twister');
    status = 'failed'; reason = ''; iterations = 0; pred = [];
    try
        validateattributes(d.Z, {'double'}, {'2d','finite','nonempty'});
        if strcmp(method,'ifpca')
            addpath(fileparts(sourcePath), '-begin');
            assert(strcmp(which('ifpca'),sourcePath),'Unexpected IF-PCA source on path');
            [pred,~,~] = ifpca(d.Z',double(d.K));
            status = 'ok'; reason = 'Authors IF-PCA v1.1, default empirical KS adjustment';
        elseif strcmp(method,'chime')
            addpath(sourcePath,'-begin');
            assert(strcmp(which('CHIME'),fullfile(sourcePath,'CHIME.m')),'Unexpected CHIME source on path');
            assert(double(d.K)==2,'CHIME supports K=2');
            [n,p] = size(d.Z); initial = double(d.initial(:));
            assert(all(ismember(initial,[1 2])) && numel(unique(initial))==2);
            omega0 = mean(initial==2);
            mu0 = [mean(d.Z(initial==1,:),1)',mean(d.Z(initial==2,:),1)'];
            centered = d.Z - mu0(:,initial)';
            S0 = centered'*centered/n;
            step = sqrt(log(p)/n);
            while cond(S0)>1e6, S0=S0+step*eye(p); end
            delta0 = mu0(:,1)-mu0(:,2);
            lambda0 = double(d.chime_lambda)+double(d.chime_rho)*step;
            beta0 = clime(S0\delta0,S0,delta0,lambda0);
            assert(all(isfinite(beta0)),'Nonfinite CHIME initializer');
            profile clear; profile on
            [omega,mu,beta,~,~,~,~,pred] = CHIME(d.Z,d.Z,ones(n,1),omega0,mu0,beta0, ...
                double(d.chime_rho),double(d.chime_lambda),double(d.chime_max_iterations),double(d.chime_tolerance));
            profile off; info = profile('info');
            entries = info.FunctionTable;
            if ~isempty(entries)
                iterations = sum([entries(strcmp({entries.FunctionName},'clime')).NumCalls]);
            end
            assert(all(isfinite([omega(:);mu(:);beta(:)])),'Nonfinite CHIME parameters');
            if iterations>=double(d.chime_max_iterations)-1
                status='nonconverged'; reason='Authors CHIME reached its iteration limit; returned labels retained';
            else
                status='ok'; reason='Authors CHIME pinned commit, original Dantzig update';
            end
        else
            error('Unknown external method');
        end
        pred=double(pred(:));
        assert(numel(pred)==size(d.Z,1) && all(ismember(pred,1:double(d.K))),'Invalid baseline labels');
        writetable(table((1:numel(pred))',pred,'VariableNames',{'observation','prediction'}),[outputPrefix '_labels.csv']);
    catch failure
        profile off
        status='failed'; reason=getReport(failure,'basic','hyperlinks','off');
        id=lower(failure.identifier);
        if contains(id,'license') || contains(id,'undefinedfunction') || ...
                contains(id,'unresolvedfunction') || contains(lower(reason),'requires one of the following')
            status='unavailable';
        end
    end
    matlabVersion = version;
    writetable(table({status},{reason},iterations,{matlabVersion}, ...
        'VariableNames',{'status','reason','iterations','matlab'}),[outputPrefix '_status.csv']);
end
