# meop_target_sim

## Styling

The pages follow the jdmax pages design guideline: https://raw.githubusercontent.com/jdmax/jdmax.github.io/main/DESIGN.md
Group: ³He targets (`g-he3`, violet). Default theme: light (`data-default-theme="light"`).

Colors, fonts, header, cells, buttons and footer come from the shared `theme.css` and `theme.js` on jmaxwell.org. Site CSS holds only layout and widgets, and uses the theme's variables.

Deliberate exceptions on the simulator (`index.html`), to keep its dense instrument layout:

- The page is 1360px wide, with body text just under 1rem and tighter panel padding.
- Presets and choices inside the control rail are shorter than 44px.
- Plots and readouts use orange for the warm pumping cell and blue for the cold target cell, not accent and ink, to match the schematic.
- The background references and the Save / load and Python status controls sit in a row under the header, not in a References panel.

`glass_joint/index.html` is built: edit `page_template.html`, then run `build_page.py`.

`discharge_schedule.html` is parked and still has its old styling.
