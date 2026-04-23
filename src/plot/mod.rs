use std::fs::File;
use std::io::BufWriter;

mod font;

const WIDTH: u32 = 1200;
const HEIGHT: u32 = 800;
const PADDING: u32 = 70;

fn set_pixel(pixels: &mut [u8], x: u32, y: u32, r: u8, g: u8, b: u8) {
    if x >= WIDTH || y >= HEIGHT {
        return;
    }

    let idx = ((y * WIDTH + x) * 3) as usize;
    pixels[idx]     = r;
    pixels[idx + 1] = g;
    pixels[idx + 2] = b;
}

fn vline(pixels: &mut [u8], x: u32, y_top: u32, y_bottom: u32, r: u8, g: u8, b: u8) {
    for y in y_top..=y_bottom {
        set_pixel(pixels, x, y, r, g, b);
    }
}

fn hline(pixels: &mut [u8], y: u32, x_left: u32, x_right: u32, r: u8, g: u8, b: u8) {
    for x in x_left..=x_right {
        set_pixel(pixels, x, y, r, g, b);
    }
}

fn magnitude(n: u64) -> u64 {
    if n == 0 { return 1; }
    let mut magnitude = 1u64;
    while magnitude * 10 <= n {
        magnitude *= 10;
    }
    magnitude
}

pub fn plot(data: Vec<f64>, output_path: String) {
    let mut pixels = vec![255u8; (WIDTH * HEIGHT * 3) as usize];

    let num_bins = 200; // 0.005 bin size over [0, 1]
    let mut bins = vec![0u32; num_bins];
    for &v in &data {
        let idx = ((v * num_bins as f64) as usize).min(num_bins - 1);
        bins[idx] += 1;
    }
    let max_count = *bins.iter().max().unwrap() as f64;

    let plot_x_min = PADDING;
    let plot_x_max = WIDTH - PADDING;
    let plot_y_min = PADDING;
    let plot_y_max = HEIGHT - PADDING;
    let plot_w = plot_x_max - plot_x_min;
    let plot_h = plot_y_max - plot_y_min;

    let bins_to_plot = 100; // Only plot up to 50%
    for (i, &count) in bins.iter().enumerate() {
        let x_left  = plot_x_min + (i as u32 * plot_w) / bins_to_plot;
        let x_right = plot_x_min + ((i + 1) as u32 * plot_w) / bins_to_plot;

        let bar_height = ((count as f64 / max_count) * plot_h as f64) as u32;
        let y_top = plot_y_max - bar_height;

        for x in x_left..x_right {
            for y in (y_top + 1)..plot_y_max {
                set_pixel(&mut pixels, x, y, 100, 149, 237);
            }
            set_pixel(&mut pixels, x, y_top, 30, 80, 180);
        }
    }

    // X and Y axix lines
    hline(&mut pixels, plot_y_max, plot_x_min, plot_x_max, 0, 0, 0);
    vline(&mut pixels, plot_x_min, plot_y_min, plot_y_max, 0, 0, 0);

    // X axis ticks
    for i in 0..=5 {
        let x = plot_x_min + (i * plot_w) / 5 + ((plot_w/bins_to_plot) as f64 * 0.5) as u32;
        vline(&mut pixels, x, plot_y_max, plot_y_max+5, 0, 0, 0);
        let text = (i as f64/10.0).to_string();
        let text_width = font::measure_string(&text);
        font::draw_string(&mut pixels, &text, x-text_width/2, plot_y_max+10)
    }


    // Determine a reasonable y-tick step size
    let mut y_tick_step_size = magnitude(max_count as u64);
    if y_tick_step_size > 1 && (max_count as u64) / y_tick_step_size < 4 {
        y_tick_step_size /= 2
    }

    // Y axis ticks
    let mut y_tick_value = 0;
    while y_tick_value < max_count as u64 {
        let y_tick_pos = plot_y_max - ((y_tick_value as f64 / max_count) * plot_h as f64) as u32;
        hline(&mut pixels, y_tick_pos, plot_x_min-5, plot_x_min, 0, 0, 0);
        let text = y_tick_value.to_string();
        let text_width = font::measure_string(&text);
        font::draw_string(&mut pixels, &text, plot_x_min - text_width - 8, y_tick_pos-font::FONT_CHAR_HEIGHT/2);
        y_tick_value += y_tick_step_size;
    }

    // Write PNG
    let file = File::create(output_path).unwrap();
    let w = BufWriter::new(file);
    let mut encoder = png::Encoder::new(w, WIDTH, HEIGHT);
    encoder.set_color(png::ColorType::Rgb);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header().unwrap();
    writer.write_image_data(&pixels).unwrap();

}
