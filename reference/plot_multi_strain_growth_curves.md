# Plot Multi-Strain Growth Curves

Plot Multi-Strain Growth Curves

## Usage

``` r
plot_multi_strain_growth_curves(
  df,
  selected_genes = NULL,
  use_raw_od = FALSE,
  color_by = "strain"
)
```

## Arguments

- df:

  data.frame containing Time_Hours, OD_Corrected, OD_Raw, Gene, Type,
  Rep_Suffix, Row, Column

- selected_genes:

  character vector of selected genes/strains

- use_raw_od:

  logical. TRUE for OD_Raw, FALSE for OD_Corrected

- color_by:

  character. "strain", "replicate", or "type"

## Value

plotly object

## Examples

``` r
curves <- expand.grid(Time_Hours = 0:4, Gene = c("WT", "g001"),
                      stringsAsFactors = FALSE)
curves$Row <- "A"
curves$Column <- ifelse(curves$Gene == "WT", "01", "02")
curves$Type <- ifelse(curves$Gene == "WT", "WT_Control", "Mutant")
curves$Rep_Suffix <- "Rep_01"
curves$OD_Corrected <- ifelse(curves$Gene == "WT", 0.2, 0.1) * curves$Time_Hours
plot_multi_strain_growth_curves(curves, selected_genes = c("WT", "g001"))

{"x":{"visdat":{"15cbf4e97d249":["function () ","plotlyVisDat"],"15cbf4715c419b":["function () ","data"],"15cbf438044be8":["function () ","data"]},"cur_data":"15cbf438044be8","attrs":{"15cbf4715c419b":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":{},"y":{},"type":"scatter","mode":"lines+markers","name":"WT","legendgroup":"WT","showlegend":true,"line":{"color":"#E41A1C","width":2},"marker":{"color":"#E41A1C","size":4},"text":{},"hoverinfo":"text","inherit":true},"15cbf438044be8":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":{},"y":{},"type":"scatter","mode":"lines+markers","name":"g001","legendgroup":"g001","showlegend":true,"line":{"color":"#377EB8","width":2},"marker":{"color":"#377EB8","size":4},"text":{},"hoverinfo":"text","inherit":true}},"layout":{"margin":{"b":50,"l":50,"t":40,"r":20},"xaxis":{"domain":[0,1],"automargin":true,"title":"Time (hours)","zeroline":false},"yaxis":{"domain":[0,1],"automargin":true,"title":"Corrected OD","zeroline":false},"legend":{"title":{"text":"Grouped by strain"},"orientation":"h","x":0,"y":1.1499999999999999},"hovermode":"closest","showlegend":true},"source":"A","config":{"modeBarButtonsToAdd":["hoverclosest","hovercompare"],"showSendToCloud":false},"data":[{"x":[0,1,2,3,4],"y":[0,0.20000000000000001,0.40000000000000002,0.60000000000000009,0.80000000000000004],"type":"scatter","mode":"lines+markers","name":"WT","legendgroup":"WT","showlegend":true,"line":{"color":"#E41A1C","width":2},"marker":{"color":"#E41A1C","size":4,"line":{"color":"rgba(31,119,180,1)"}},"text":["<b>Strain: <\/b>WT<br><b>Well: <\/b>A01<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>0 h<br><b>OD: <\/b>0","<b>Strain: <\/b>WT<br><b>Well: <\/b>A01<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>1 h<br><b>OD: <\/b>0.2","<b>Strain: <\/b>WT<br><b>Well: <\/b>A01<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>2 h<br><b>OD: <\/b>0.4","<b>Strain: <\/b>WT<br><b>Well: <\/b>A01<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>3 h<br><b>OD: <\/b>0.6","<b>Strain: <\/b>WT<br><b>Well: <\/b>A01<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>4 h<br><b>OD: <\/b>0.8"],"hoverinfo":["text","text","text","text","text"],"error_y":{"color":"rgba(31,119,180,1)"},"error_x":{"color":"rgba(31,119,180,1)"},"xaxis":"x","yaxis":"y","frame":null},{"x":[0,1,2,3,4],"y":[0,0.10000000000000001,0.20000000000000001,0.30000000000000004,0.40000000000000002],"type":"scatter","mode":"lines+markers","name":"g001","legendgroup":"g001","showlegend":true,"line":{"color":"#377EB8","width":2},"marker":{"color":"#377EB8","size":4,"line":{"color":"rgba(255,127,14,1)"}},"text":["<b>Strain: <\/b>g001<br><b>Well: <\/b>A02<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>0 h<br><b>OD: <\/b>0","<b>Strain: <\/b>g001<br><b>Well: <\/b>A02<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>1 h<br><b>OD: <\/b>0.1","<b>Strain: <\/b>g001<br><b>Well: <\/b>A02<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>2 h<br><b>OD: <\/b>0.2","<b>Strain: <\/b>g001<br><b>Well: <\/b>A02<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>3 h<br><b>OD: <\/b>0.3","<b>Strain: <\/b>g001<br><b>Well: <\/b>A02<br><b>Plate: <\/b>Plate<br><b>Time: <\/b>4 h<br><b>OD: <\/b>0.4"],"hoverinfo":["text","text","text","text","text"],"error_y":{"color":"rgba(255,127,14,1)"},"error_x":{"color":"rgba(255,127,14,1)"},"xaxis":"x","yaxis":"y","frame":null}],"highlight":{"on":"plotly_click","persistent":false,"dynamic":false,"selectize":false,"opacityDim":0.20000000000000001,"selected":{"opacity":1},"debounce":0},"shinyEvents":["plotly_hover","plotly_click","plotly_selected","plotly_relayout","plotly_brushed","plotly_brushing","plotly_clickannotation","plotly_doubleclick","plotly_deselect","plotly_afterplot","plotly_sunburstclick"],"base_url":"https://plot.ly"},"evals":[],"jsHooks":[]}
```
