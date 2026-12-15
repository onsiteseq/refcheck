-- Format the existing Markdown for a standalone manuscript PDF.

function Pandoc(doc)
  local first = doc.blocks[1]
  if first and first.t == 'Header' and first.level == 1 then
    doc.meta.title = pandoc.MetaInlines(first.content)
    doc.blocks:remove(1)
  end
  return doc:walk({
    Link = function(link)
      local anchor = link.target:match('^tables%.md(#.+)$')
      if anchor then
        link.target = anchor
      elseif link.target == 'REPRODUCIBILITY.md' then
        link.target = '#reproducibility-manifest--refcheck-manuscript-draft'
      end
      return link
    end,
    Header = function(header)
      if header.identifier == 'count-tables-for-the-manuscript' then
        return {pandoc.RawBlock('latex', '\\clearpage'), header}
      end
    end,
    Str = function(str)
      -- DOI labels and genomic ranges also need legal breaks in justified prose.
      if str.text:match('^doi:') then
        local parts = pandoc.List()
        local start = 1
        for i = 1, #str.text do
          if str.text:sub(i, i):match('[:/.]') then
            parts:insert(pandoc.Str(str.text:sub(start, i)))
            parts:insert(pandoc.RawInline('latex', '\\allowbreak{}'))
            start = i + 1
          end
        end
        if start <= #str.text then parts:insert(pandoc.Str(str.text:sub(start))) end
        return parts
      end
      local accessionRange, beginRange, endRange = str.text:match('^(DS%d+%.%d+:)([^–]+)–(.+)$')
      if accessionRange then
        return {pandoc.Str(accessionRange), pandoc.RawInline('latex', '\\allowbreak{}'),
                pandoc.Str(beginRange .. '–'), pandoc.RawInline('latex', '\\allowbreak{}'),
                pandoc.Str(endRange)}
      end
      -- Keep the complete HGVS allele, but allow a line break after the accession.
      local accession, change = str.text:match('^(NC_%d+%.%d+:)(g%..+)$')
      if accession then
        return {pandoc.Str(accession), pandoc.RawInline('latex', '\\allowbreak{}'), pandoc.Str(change)}
      end
    end,
    Code = function(code)
      -- Long relative paths must wrap in article prose without changing their text.
      if #code.text > 24 and code.text:find('/', 1, true) then
        local parts = pandoc.List()
        local start = 1
        for i = 1, #code.text do
          local char = code.text:sub(i, i)
          if char == '/' or char == '_' or char == '-' or char == '.' then
            parts:insert(pandoc.Code(code.text:sub(start, i)))
            parts:insert(pandoc.RawInline('latex', '\\allowbreak{}'))
            start = i + 1
          end
        end
        if start <= #code.text then parts:insert(pandoc.Code(code.text:sub(start))) end
        return parts
      end
      -- Long snake_case identifiers must wrap inside a narrow table column;
      -- without a break opportunity they run over the next column's text.
      if #code.text > 20 and code.text:find('_', 1, true) then
        local parts = pandoc.List()
        local start = 1
        for i = 1, #code.text do
          if code.text:sub(i, i) == '_' then
            parts:insert(pandoc.Code(code.text:sub(start, i)))
            parts:insert(pandoc.RawInline('latex', '\\allowbreak{}'))
            start = i + 1
          end
        end
        if start <= #code.text then parts:insert(pandoc.Code(code.text:sub(start))) end
        return parts
      end
      if #code.text > 18 and code.text:match('^[0-9a-f]+$') then
        local parts = pandoc.List()
        for i = 1, #code.text, 14 do
          if i > 1 then parts:insert(pandoc.RawInline('latex', '\\allowbreak{}')) end
          parts:insert(pandoc.Code(code.text:sub(i, i + 13)))
        end
        return parts
      end
    end,
    Table = function(t)
      local widths = {
        [2] = {0.77, 0.17},
        [4] = {0.54, 0.13, 0.11, 0.14},
        [5] = {0.17, 0.16, 0.27, 0.13, 0.20},
        -- Case / Record / Assertion / Verdict / ok / mismatch, in both supplements:
        -- equal shares let the long case names overlap the Record column.
        [6] = {0.26, 0.22, 0.20, 0.13, 0.06, 0.13},
        [9] = {0.065, 0.08, 0.095, 0.105, 0.105, 0.08, 0.13, 0.145, 0.17}
      }
      local head = t.head.rows[1]
      local first = head and pandoc.utils.stringify(head.cells[1].contents)
      -- Keyed by header and column count: 'Case' heads both a 4-column and a
      -- 6-column table, and a width list of the wrong length leaves gaps.
      local byHeader = {
        ['Analysis/4'] = {0.16, 0.32, 0.30, 0.17},
        -- Record carries `codon_start=N`, which overruns an equal share and
        -- prints on top of the next column.
        ['Case/4'] = {0.22, 0.22, 0.26, 0.30},
        ['Случай/4'] = {0.22, 0.22, 0.26, 0.30},
      }
      local selected = byHeader[first .. '/' .. #t.colspecs] or widths[#t.colspecs]
      if selected then
        local specs = {}
        for i, spec in ipairs(t.colspecs) do
          specs[i] = {spec[1], selected[i]}
        end
        t.colspecs = specs
      end
      return {pandoc.RawBlock('latex', '\\begingroup\\small'), t, pandoc.RawBlock('latex', '\\endgroup')}
    end
  })
end
