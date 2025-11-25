function beginning_of_data = frame_sync(rx_signal, conf)
% FRAME_SYNC  Find start of frame using SC BPSK preamble.
%
%   beginning_of_data = frame_sync(rx_signal, conf)
%
%   rx_signal : matched-filtered received signal (complex, oversampled)
%   conf.sc.nsyms    : preamble length in symbols
%   conf.sc.os_factor: oversampling factor for SC preamble (fs / f_sym)
%
%   Returns:
%       beginning_of_data : index (in rx_signal) of the first *data* sample
%                           after the preamble. If not found, returns -1.

    % Simple sanity check
    if rx_signal(1) == 0
        warning('Signal seems to be noise-free. Frame synchronizer may not work correctly.');
    end

    detection_threshold = 15;

    % --- Updated names: use SC preamble fields from conf ---
    frame_sync_length = conf.sc.nsyms;      % length of preamble in symbols
    L                 = conf.sc.os_factor;  % oversampling factor (samples/symbol)

    % Generate the known preamble sequence (same as in TX):
    % TX: preamble_bpsk = 1 - 2 * lfsr_framesync(...);
    frame_sync_sequence = 1 - 2 * lfsr_framesync(frame_sync_length);   % column of +/-1

    % Variables to refine the peak within L samples (because of oversampling)
    current_peak_value    = 0;
    samples_after_threshold = L;

    % Slide correlator over rx_signal
    for i = L * frame_sync_length + 1 : length(rx_signal)
        % Take every L-th sample over frame_sync_length symbols
        r = rx_signal(i - L * frame_sync_length : L : i - L);
        c = frame_sync_sequence.' * r;      % correlation
        T = abs(c)^2 / abs(r' * r);         % normalized test statistic

        if (T > detection_threshold || samples_after_threshold < L)
            samples_after_threshold = samples_after_threshold - 1;
            if (T > current_peak_value)
                beginning_of_data  = i;
                current_peak_value = T;
            end
            if samples_after_threshold == 0
                return;
            end
        end
    end

    % If we get here, nothing was detected
    beginning_of_data = -1;
    warning('No synchronization sequence found.');
end
