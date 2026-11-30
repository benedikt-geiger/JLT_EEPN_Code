function P = compensation_order(scheme)
%COMPENSATION_ORDER Compensation order P of a scheme name of paper Tab. II.
%   P = eepn.theory.compensation_order(scheme) with
%     'LOPC'   LO phase cancellation   P = NaN (no polynomial order)
%     'CPR'    carrier phase recovery  P = 0
%     'TR'     timing recovery         P = 1
%     'AF<P>'  compensation of order P, e.g. 'AF8' -> P = 8
%   This is the only place that translates scheme names into orders.

    switch scheme
        case 'LOPC'
            P = NaN;
        case 'CPR'
            P = 0;
        case 'TR'
            P = 1;
        otherwise
            tokens = regexp(scheme, '^AF(\d+)$', 'tokens', 'once');
            if isempty(tokens)
                error('eepn:theory:unknownScheme', ...
                    'Unknown scheme "%s" (expected LOPC, CPR, TR or AF<P>, e.g. AF8).', scheme);
            end
            P = str2double(tokens{1});
    end
end
