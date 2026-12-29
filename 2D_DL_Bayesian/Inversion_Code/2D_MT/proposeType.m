function ptype = proposeType(iteration, propose, CData)
if CData.hiercal_bayesian && CData.static_bayesian
    if mod(iteration, 2) == 0
        if propose < CData.proposal_bdm(1)
            ptype = 1;       % cell birth
        elseif propose < CData.proposal_bdm(2)
            ptype = 2;       % cell death
        elseif propose < CData.proposal_bdm(3)
            ptype = 3;       % cell move
        end
    else
        if propose < CData.proposal_cns(1)
            ptype = 4;
        elseif propose < CData.proposal_cns(2)
            ptype = 5;
        elseif propose < CData.proposal_cns(3)
            ptype = 6;
        end
    end
elseif CData.hiercal_bayesian || CData.static_bayesian
    % Follow the even-odd approach in case we have either hierical or
    % static_bayesian shift case
    if mod(iteration, 2) == 0
        if propose < CData.proposal_bdm(1)
            ptype = 1;       % cell birth
        elseif propose < CData.proposal_bdm(2)
            ptype = 2;       % cell death
        elseif propose < CData.proposal_bdm(3)
            ptype = 3;       % cell move
        end
    else
        if propose < CData.proposal_cn(1)
            ptype = 4;
        elseif propose < CData.proposal_cn(2)
            if CData.hiercal_bayesian
                ptype = 5;
            end
            if CData.static_bayesian
                ptype = 6;
            end
        end
    end
else
    % Follow only the 1 step approach
    if propose < CData.proposal_bdmsn(1)
        ptype = 1;       % cell birth
    elseif propose < CData.proposal_bdmsn(2)
        ptype = 2;       % cell death
    elseif propose < CData.proposal_bdmsn(3)
        ptype = 3;       % cell move
    else
        ptype = 4;       % cell move
    end
end
end