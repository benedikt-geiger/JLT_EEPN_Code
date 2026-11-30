function write_csv(file_path, column_header, values)
%WRITE_CSV Numeric matrix as a comma-separated text file with a one-line header (for pgfplots).
%   eepn.io.write_csv(file_path, column_header, values) writes column_header, e.g.
%   'Index,Lambda', followed by one line per row of values with 10 significant digits.

    file_id = fopen(file_path, 'w');
    if file_id < 0
        error('eepn:io:cannotOpen', 'Cannot open %s for writing.', file_path);
    end
    fprintf(file_id, '%s\n', column_header);
    row_format = [repmat('%.10g,', 1, size(values, 2) - 1), '%.10g\n'];
    fprintf(file_id, row_format, values.');
    fclose(file_id);
end
