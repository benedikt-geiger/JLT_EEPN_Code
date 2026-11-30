function mean_normalized = normalized_mean_distortion_power(P)
%NORMALIZED_MEAN_DISTORTION_POWER Mean EEPN distortion power after compensation of order P (paper eq. TGN:mean_order).
%   mean_normalized = eepn.theory.normalized_mean_distortion_power(P) returns
%   E{sigma2_EEPN,l}/(2 pi Delta_nu tau_CD) = (P+1)/(2(2P+1)(2P+3)) for P >= 0 (elementwise), i.e.
%   1/6 for CPR and 1/15 for TR. Multiply by sigma_ph^2*N_CD for the absolute power.

    mean_normalized = (P + 1)./(2*(2*P + 1).*(2*P + 3));
end
