# Plot Replicate Growth Curves

Plot Replicate Growth Curves

## Usage

``` r
plot_replicate_growth_curves(replicate_data, stain_hr = 26)
```

## Arguments

- replicate_data:

  data.frame containing Time_Hours, OD_Raw or OD_Corrected, Row, Column,
  Gene, Rep_Suffix

- stain_hr:

  numeric staining hour threshold

## Value

plotly object

## Examples

``` r
curves <- expand.grid(Time_Hours = 0:4, Column = c("01", "02"),
                      stringsAsFactors = FALSE)
curves$Row <- "A"
curves$Gene <- "g001"
curves$Rep_Suffix <- ifelse(curves$Column == "01", "Rep_01", "Rep_02")
curves$OD_Raw <- 0.1 + ifelse(curves$Column == "01", 0.10, 0.12) * curves$Time_Hours
plot_replicate_growth_curves(curves, stain_hr = 4)

{"x":{"visdat":{"15cbf4f633bf":["function () ","plotlyVisDat"],"15cbf466574144":["function () ","data"],"15cbf47a98d6b0":["function () ","data"]},"cur_data":"15cbf47a98d6b0","attrs":{"15cbf466574144":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":{},"y":{},"type":"scatter","mode":"lines+markers","name":"A01 (Rep_01)","line":{"color":"#2EC4B6","width":2},"marker":{"color":"#2EC4B6","size":6},"text":{},"hoverinfo":"text","inherit":true},"15cbf47a98d6b0":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":{},"y":{},"type":"scatter","mode":"lines+markers","name":"A02 (Rep_02)","line":{"color":"#FF9F1C","width":2},"marker":{"color":"#FF9F1C","size":6},"text":{},"hoverinfo":"text","inherit":true},"15cbf47a98d6b0.1":{"x":4,"y":0,"xend":4,"yend":0.63800000000000001,"type":"scatter","mode":"lines","line":{"color":"#7B1FA2","dash":"dash","width":1.5},"name":"Staining (4h)","showlegend":true,"inherit":false}},"layout":{"margin":{"b":60,"l":60,"t":40,"r":20},"xaxis":{"domain":[0,1],"automargin":true,"title":"Time (hours)","zeroline":false},"yaxis":{"domain":[0,1],"automargin":true,"title":"OD (raw)","zeroline":false},"legend":{"orientation":"h","x":0,"y":-0.14999999999999999},"hovermode":"closest","showlegend":true},"source":"A","config":{"modeBarButtonsToAdd":["hoverclosest","hovercompare"],"showSendToCloud":false,"displayModeBar":true},"data":[{"x":[0,1,2,3,4],"y":[0.10000000000000001,0.20000000000000001,0.30000000000000004,0.40000000000000002,0.5],"type":"scatter","mode":"lines+markers","name":"A01 (Rep_01)","line":{"color":"#2EC4B6","width":2},"marker":{"color":"#2EC4B6","size":6,"line":{"color":"rgba(31,119,180,1)"}},"text":["Well: A01<br>Time: 0h<br>OD: 0.1","Well: A01<br>Time: 1h<br>OD: 0.2","Well: A01<br>Time: 2h<br>OD: 0.3","Well: A01<br>Time: 3h<br>OD: 0.4","Well: A01<br>Time: 4h<br>OD: 0.5"],"hoverinfo":["text","text","text","text","text"],"error_y":{"color":"rgba(31,119,180,1)"},"error_x":{"color":"rgba(31,119,180,1)"},"xaxis":"x","yaxis":"y","frame":null},{"x":[0,1,2,3,4],"y":[0.10000000000000001,0.22,0.33999999999999997,0.45999999999999996,0.57999999999999996],"type":"scatter","mode":"lines+markers","name":"A02 (Rep_02)","line":{"color":"#FF9F1C","width":2},"marker":{"color":"#FF9F1C","size":6,"line":{"color":"rgba(255,127,14,1)"}},"text":["Well: A02<br>Time: 0h<br>OD: 0.1","Well: A02<br>Time: 1h<br>OD: 0.22","Well: A02<br>Time: 2h<br>OD: 0.34","Well: A02<br>Time: 3h<br>OD: 0.46","Well: A02<br>Time: 4h<br>OD: 0.58"],"hoverinfo":["text","text","text","text","text"],"error_y":{"color":"rgba(255,127,14,1)"},"error_x":{"color":"rgba(255,127,14,1)"},"xaxis":"x","yaxis":"y","frame":null},{"x":[4,4],"y":[0,0.63800000000000001],"type":"scatter","mode":"lines","line":{"color":"#7B1FA2","dash":"dash","width":1.5},"name":"Staining (4h)","showlegend":true,"marker":{"color":"rgba(44,160,44,1)","line":{"color":"rgba(44,160,44,1)"}},"error_y":{"color":"rgba(44,160,44,1)"},"error_x":{"color":"rgba(44,160,44,1)"},"xaxis":"x","yaxis":"y","frame":null}],"highlight":{"on":"plotly_click","persistent":false,"dynamic":false,"selectize":false,"opacityDim":0.20000000000000001,"selected":{"opacity":1},"debounce":0},"shinyEvents":["plotly_hover","plotly_click","plotly_selected","plotly_relayout","plotly_brushed","plotly_brushing","plotly_clickannotation","plotly_doubleclick","plotly_deselect","plotly_afterplot","plotly_sunburstclick"],"base_url":"https://plot.ly"},"evals":[],"jsHooks":[]}
```
