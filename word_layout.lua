-- Word layout, used by report.R.
-- All documents: displayed equations with \tag{n} become a borderless row with the number at the right margin (Word drops \tag), and table titles get the style "Table Caption".
-- With -M layout=journal (manuscript): title page, sections as first-level headings, "[Table n near here]" in the text, and after the references the tables on separate pages, the figure captions and the figures.

local function styled(blocks, name) return pandoc.Div(blocks, pandoc.Attr('', {}, {['custom-style'] = name})) end
local function starts(b, pat) return b.t == 'Para' and b.content[1] ~= nil and b.content[1].t == 'Strong' and pandoc.utils.stringify(b):match(pat) end
local newpage = pandoc.RawBlock('openxml', '<w:p><w:r><w:br w:type="page"/></w:r></w:p>')

local function numbered(m, n)
  local cell = function(x) return {styled({pandoc.Para(x)}, 'Equation')} end
  local t = pandoc.utils.from_simple_table(pandoc.SimpleTable({}, {pandoc.AlignLeft, pandoc.AlignCenter, pandoc.AlignRight}, {0.07, 0.86, 0.07}, {}, {{cell({}), cell({m}), cell({pandoc.Str(n)})}}))
  t.attr = pandoc.Attr('', {}, {['custom-style'] = 'EquationTable'}) -- for tables pandoc writes the id of the style and does not look up its name
  return t
end

local function equations(p)
  local out, cur = {}, {}
  local function flush()
    while #cur > 0 and (cur[1].t == 'SoftBreak' or cur[1].t == 'Space') do table.remove(cur, 1) end
    while #cur > 0 and (cur[#cur].t == 'SoftBreak' or cur[#cur].t == 'Space') do table.remove(cur) end
    if #cur > 0 then out[#out + 1] = pandoc.Para(cur) end
    cur = {}
  end
  for _, x in ipairs(p.content) do
    local n = x.t == 'Math' and x.mathtype == 'DisplayMath' and x.text:match('\\tag{([%w%.]+)}')
    if n then
      x.text = x.text:gsub('%s*\\tag{[%w%.]+}', '')
      flush()
      out[#out + 1] = numbered(x, '(' .. n .. ')')
    else
      cur[#cur + 1] = x
    end
  end
  if #out == 0 then return nil end
  flush()
  return out
end

local function captions(blocks)
  for i, b in ipairs(blocks) do
    if starts(b, '^Table S?%d+%.') then blocks[i] = styled({b}, 'Table Caption') end
  end
  return blocks
end

local function journal(doc)
  local src, out, tables, figures = {}, {}, {}, {}
  for _, b in ipairs(doc.blocks) do
    if not (b.t == 'RawBlock' and b.format == 'html') then src[#src + 1] = b end
  end
  local i, refs = 1, false
  while i <= #src do
    local b = src[i]
    local text = pandoc.utils.stringify(b)
    if b.t == 'Header' then
      refs = text == 'References'
      if b.level == 1 then
        out[#out + 1] = styled({pandoc.Para(b.content)}, 'Title')
      else
        if text == 'Abstract' or text:match('^1%. ') then out[#out + 1] = newpage end
        b.level = b.level - 1
        out[#out + 1] = b
      end
    elseif b.t == 'Para' and #b.content == 1 and b.content[1].t == 'Image' then
      local cap = src[i + 1]
      local n = cap ~= nil and starts(cap, '^Figure (%d+)%.')
      if not n then error('image without a caption: ' .. b.content[1].src) end
      b.content[1].attributes.width = '6.2in'
      figures[#figures + 1] = {n = n, image = b, caption = cap}
      out[#out + 1] = styled({pandoc.Para('[Figure ' .. n .. ' near here]')}, 'Near Here')
      i = i + 1
    elseif starts(b, '^Table (%d+)%.') then
      local n, tab, notes = starts(b, '^Table (%d+)%.'), src[i + 1], src[i + 2]
      if tab == nil or tab.t ~= 'Table' then error('no table after the title of Table ' .. n) end
      i = i + 1
      if notes ~= nil and notes.t == 'Para' and #notes.content == 1 and notes.content[1].t == 'Emph' then
        notes = styled({pandoc.Para(notes.content[1].content)}, 'Table Notes')
        i = i + 1
      else
        notes = nil
      end
      tables[#tables + 1] = {caption = styled({b}, 'Table Caption'), tab = tab, notes = notes}
      out[#out + 1] = styled({pandoc.Para('[Table ' .. n .. ' near here]')}, 'Near Here')
    elseif b.t == 'OrderedList' or b.t == 'BulletList' then
      out[#out + 1] = b:walk({Plain = function(p) return pandoc.Para(p.content) end}) -- body text, not the small type of table cells
    elseif refs and b.t == 'Para' then
      out[#out + 1] = styled({b}, 'Bibliography')
    else
      out[#out + 1] = b
    end
    i = i + 1
  end
  for _, t in ipairs(tables) do
    out[#out + 1] = newpage
    out[#out + 1] = t.caption
    out[#out + 1] = t.tab
    if t.notes then out[#out + 1] = t.notes end
  end
  out[#out + 1] = newpage
  out[#out + 1] = pandoc.Header(1, 'Figure captions')
  for _, f in ipairs(figures) do out[#out + 1] = f.caption end
  for _, f in ipairs(figures) do
    out[#out + 1] = newpage
    out[#out + 1] = styled({pandoc.Para('Figure ' .. f.n), f.image}, 'Figure Page')
  end
  doc.blocks = out
  return doc
end

return {
  {Para = equations},
  {Pandoc = function(doc)
    if doc.meta.layout and pandoc.utils.stringify(doc.meta.layout) == 'journal' then return journal(doc) end
    doc.blocks = captions(doc.blocks)
    return doc
  end}
}
