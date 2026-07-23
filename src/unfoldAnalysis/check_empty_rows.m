function EEG_out = check_empty_rows(EEG_in)
    % Checks for events with empty latency fields in an EEG structure
    % and removes them.
    %
    % Input:
    %   EEG_in  - Input EEG structure (from EEGLAB)
    %
    % Output:
    %   EEG_out - Output EEG structure, potentially with events removed

    % Initialize output as the input; modifications will happen to EEG_out
    EEG_out = EEG_in;

    if isfield(EEG_out, 'event') && ~isempty(EEG_out.event)
        try % Wrap in try-catch for robustness
            % 1. Check if 'latency' field exists in the event structure array
            %    (Handles cases where 'event' exists but is not structured as expected)
            if ~isfield(EEG_out.event, 'latency')
                 warning('EEG.event structure does not contain a "latency" field. Cannot check for empty latencies.');
                 % Return the unmodified EEG structure in this case
                 return; 
            end

            % 2. Find events where the 'latency' field is empty
            isEmptyLatency = arrayfun(@(x) isempty(x.latency), EEG_out.event);

            % 3. Check if any such events were found
            if any(isEmptyLatency)
                numToRemove = sum(isEmptyLatency); % Count how many events will be removed
                fprintf('Found %d event(s) with empty latency. Removing them.\n', numToRemove);

                % 4. Remove the problematic events using logical indexing
                EEG_out.event = EEG_out.event(~isEmptyLatency);

                fprintf('Removed events. New event count: %d\n', numel(EEG_out.event));
            else
                disp('No events with empty latency found.');
            end
        catch ME
            warning('An error occurred while checking/removing empty latency events: %s', ME.message);
            % In case of error during processing, return the original EEG_out structure
            % (which is currently same as EEG_in)
        end
    else
        disp('EEG structure does not have an "event" field or it is empty.');
    end
    
    % The modified (or original if no changes needed/possible) EEG_out is returned
end