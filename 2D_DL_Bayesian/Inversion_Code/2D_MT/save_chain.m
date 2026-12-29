function status = save_chain(results_all, is, CData, swapCount, M1, M2, ...
    dobs, destination_folder)

% In this part we will simply collect the whole chain and later process
% the chain as per our convience (using burn-in and thinning)
% Now please store the data for each step,
fprintf('%s','Storing data for all the chains ...')
if mod(is, 5) == 0 || is == CData.nsteps
    for ic = 1:CData.nChains
        if strcmpi(CData.inversion_method,'MT')
            filename = ['MT_TD_Chain_',sprintf('%03d',ic),'.mat'];
        elseif strcmpi(CData.inversion_method,'DC')
            filename = ['DC_TD_Chain_',sprintf('%03d',ic),'.mat'];
        elseif strcmpi(CData.inversion_method,'MT_DC')
            filename = ['MT_DC_TD_Chain_',sprintf('%03d',ic),'.mat'];
        end
        % copy the samples to store them in a single variable
        samples = results_all(ic,:);

        % Write to a temporary file first and replace the old chain file
        % only after the save has succeeded, so a crash or a full disk
        % during the save never leaves the chain without a valid file.
        tmpname = [filename, '.tmp'];
        if exist(tmpname,'file')
            delete(tmpname)
        end
        save(tmpname,'samples','swapCount','CData','M1','M2',...
            'dobs', 'is','-v7.3');
        [ok, msg] = movefile(tmpname, filename, 'f');
        if ~ok
            error('Could not replace %s with %s: %s', filename, tmpname, msg);
        end
        try
            copyfile(filename, destination_folder);
        catch
        end
    end
end
fprintf('%s\n','done');
status = 1;
end
