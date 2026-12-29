function status = print_info(CData, results_all, ...
    nRMS0, model_m0, data_sigma, is, fid)
% Print the acceptance information of the last step for every chain, on the
% command window and in the log file.
%
%   accepted / iterations: one proposal and one stored row per iteration;
%            AR % = accepted / iterations is the true acceptance rate
%   FM     : number of forward calculations (first + delayed stage)
%   per move (acc/prop %): accepted / proposed, proposals outside the prior
%            included
%   1st / DR: acceptance per attempt of the first and delayed stage (move
%            and rho change)
names = {'birth', 'death', 'move', 'rho', 'noise', 'static'};
use = [1 2 3 4];
if CData.hiercal_bayesian, use(end+1) = 5; end
if CData.static_bayesian,  use(end+1) = 6; end

for ic = 1:CData.nChains
    s = results_all(ic);
    a = s.acceptance_all;
    cnt = s.acceptance_count;
    naccept = sum(s.accepted);
    nrms = nRMS0{ic}(1);

    L = {};
    L{end+1} = sprintf('Chain %2d  step %4d  T %6.2f | accepted %6d  iterations %8d  AR %6.2f %%  FM %8d | nRMS %8.3f  cells %3d', ...
        ic, is, s.temperature, naccept, s.iterations, 100*naccept/max(s.iterations,1), ...
        sum(cnt(:)), nrms, size(model_m0{ic},1));
    txt = '   per move (acc/prop %):';
    for t = use
        txt = [txt sprintf('  %s %5.2f', names{t}, 100*cnt(1,t)/max(s.nproposed(t),1))]; %#ok<AGROW>
    end
    L{end+1} = txt;
    L{end+1} = sprintf('   move  1st %5.2f  DR %5.2f  |  rho  1st %5.2f  DR %5.2f   (%% per attempt)', ...
        a(8), a(9), a(10), a(11));
    if CData.hiercal_bayesian
        L{end+1} = ['   sigma_errors ' sprintf('%8.4f ', data_sigma{ic})];
    end

    for k = 1:numel(L)
        fprintf('%s\n', L{k});
        if nargin >= 7 && ~isempty(fid) && fid > 0
            fprintf(fid, '%s\n', L{k});
        end
    end
end
status = 1;
end
