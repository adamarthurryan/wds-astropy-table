from astropy.table import Table

# column format per https://www.astro.gsu.edu/wds/Webtextfiles/wdsweb_format.txt

# parse the file and return an array of rows
# header_lines: the number of lines to skip at the top of the file.
# data_start: optional compiled regex; after the header_lines, further lines are skipped
#   until the first line that it matches (so a file with an extra or missing header line
#   still parses). Lines after the first data line are never skipped.
# The number of lines skipped is recorded in table.meta['header_lines'], and their text
# (without line endings) in table.meta['header'].
def parse_file(filename, columns, header_lines, data_start=None):
   with open(filename, "r") as file:
      line_num = 0
      header = []
      in_data = False
      rows = []
      #read the file line by line
      for line in file:
         line_num += 1
         #skip the header
         if not in_data:
            if line_num <= header_lines or (data_start is not None and not data_start.match(line)):
               header.append(line.rstrip('\r\n'))
               continue
            in_data = True

         row = parse_line(line_num, line, columns)
         rows.append(row)
      
      # load data into an astropy table
      table = Table(rows=rows)
      table.meta['header_lines'] = len(header)
      table.meta['header'] = header

      return table

# parse a line and return a dictionary of fields
# end=None reads the field to the end of the line (for a variable-width last field)
def parse_line(line_num, line, columns):
   row = {}
   for column in columns:
      (start,end,format,key) = column
      if end is None:
         row[key] = parse_field(line_num, line[start-1:].rstrip('\r\n'), format)
      elif end<=len(line):
         data_str = line[start-1:end]
         data = parse_field(line_num, data_str, format)
         row[key]=data

   return row

# parse the string field data with the given format
def parse_field(line_num, data_str, format):
   data_str = data_str.rstrip()
   # empty strings stay empty strings
   match(format):
      case 's':
         return data_str
      # conversion errors produce NaN
      case 'i':
         try:
            return int(data_str)
         except Exception as e:
            return float('nan')
      case 'f':
         try:
            return float(data_str)
         except Exception as e:
            return float('nan')

      # unknown formats are empty strings
      case _:
         return ""
         
