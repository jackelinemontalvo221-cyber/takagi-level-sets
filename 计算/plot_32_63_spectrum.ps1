# Redraw the local dimension spectrum of the Takagi fiber at 32/63.
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Windows.Forms.DataVisualization
Add-Type -AssemblyName System.Drawing
$chart = [System.Windows.Forms.DataVisualization.Charting.Chart]::new()
$chart.Width = 1320
$chart.Height = 740
$chart.BackColor = [Drawing.Color]::White
$chart.AntiAliasing = 'All'
$chart.TextAntiAliasingQuality = 'High'
$area = $chart.ChartAreas.Add('spectrum')
$area.BackColor = [Drawing.Color]::FromArgb(250,251,252)
$area.AxisX.Minimum = 0
$area.AxisX.Maximum = 1
$area.AxisX.Interval = 0.1
$area.AxisY.Minimum = 0.10
$area.AxisY.Maximum = 0.25
$area.AxisY.Interval = 0.025
$area.AxisX.Title = '长块在全部返回块中的比例  f'
$area.AxisY.Title = 'Hausdorff 维数'
$area.AxisY.LabelStyle.Format = '0.000'
$area.AxisX.LabelStyle.Format = '0.0;0.0;0.0'
foreach ($axisObj in @($area.AxisX,$area.AxisY)) {
    $axisObj.LineColor = [Drawing.Color]::FromArgb(87,102,116)
    $axisObj.MajorGrid.LineColor = [Drawing.Color]::FromArgb(223,228,232)
    $axisObj.MajorTickMark.LineColor = [Drawing.Color]::FromArgb(87,102,116)
    $axisObj.TitleFont = [Drawing.Font]::new('Microsoft YaHei',15)
    $axisObj.LabelStyle.Font = [Drawing.Font]::new('Arial',13)
    $axisObj.LabelStyle.ForeColor = [Drawing.Color]::FromArgb(48,62,72)
    $axisObj.IsMarginVisible = $false
}
$titleText = $chart.Titles.Add('高度 32/63 处的局部水平集维数谱')
$titleText.Font = [Drawing.Font]::new('Microsoft YaHei',22,[Drawing.FontStyle]::Bold)
$titleText.ForeColor = [Drawing.Color]::FromArgb(35,50,63)
$legend = $chart.Legends.Add('labels')
$legend.Docking = 'Top'
$legend.Alignment = 'Center'
$legend.Font = [Drawing.Font]::new('Microsoft YaHei',13)
$spectrum = $chart.Series.Add('具有该局部维数的全部点')
$localClass = $chart.Series.Add('一个局部水平集')
$peak = $chart.Series.Add('maximum')
$spectrum.Color = [Drawing.Color]::FromArgb(18,94,148)
$localClass.Color = [Drawing.Color]::FromArgb(174,85,31)
$localClass.BorderDashStyle = 'Dash'
foreach ($seriesObj in @($spectrum,$localClass)) {
    $seriesObj.ChartType = 'Line'
    $seriesObj.BorderWidth = 4
    $seriesObj.Legend = 'labels'
}
for ($i = 0; $i -le 500; $i++) {
    $f = $i/500.0
    $entropy = 0.0
    if ($i -gt 0 -and $i -lt 500) {
        $entropy = -($f*[Math]::Log($f,2)+(1-$f)*[Math]::Log(1-$f,2))
    }
    $den = 6+12*$f
    [void]$spectrum.Points.AddXY($f,($entropy+1+$f)/$den)
    [void]$localClass.Points.AddXY($f,(1+$f)/$den)
}
$peak.ChartType = 'Point'
$peak.IsVisibleInLegend = $false
$peak.Color = $spectrum.Color
$peak.MarkerStyle = 'Circle'
$peak.MarkerSize = 10
[void]$peak.Points.AddXY(0.229083002940752,0.229225426365596)
$peak.Points[0].Label = '整体维数  0.229225'
$peak.Font = [Drawing.Font]::new('Microsoft YaHei',13)
$peak.LabelForeColor = $spectrum.Color
$dest = Join-Path $PSScriptRoot '32-63-局部维数谱.png'
$chart.SaveImage($dest,[System.Windows.Forms.DataVisualization.Charting.ChartImageFormat]::Png)
$chart.Dispose()
