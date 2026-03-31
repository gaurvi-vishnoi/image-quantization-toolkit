# Image Quantization Toolkit

**Author:** Gaurvi Vishnoi

A C++ implementation of various color quantization techniques for image compression, comparing uniform quantization, histogram-based (logarithmic) quantization, and Lloyd-Max optimal quantization algorithms.

## What This Project Does

This toolkit analyzes and demonstrates different color quantization strategies for reducing image bit-depth while minimizing visual quality loss. It's useful for:

- **Multimedia Research**: Compare quantization algorithms (uniform, histogram equalization, Lloyd-Max)
- **Image Compression Studies**: Analyze MSE/MAE trade-offs at different bit rates (1-24 bits total)
- **Educational Purposes**: Visualize how different quantization methods affect image quality
- **Optimal Bit Allocation**: Find the best RGB bit distribution for a given total bit budget
- **Batch Processing**: Analyze entire image datasets systematically

### Key Features
- Three quantization modes: Uniform, Histogram-based (log), and Lloyd-Max optimal
- Configurable total bit budget (Q) split across RGB channels
- Extra credit: Exhaustive search for optimal per-channel bit allocation
- Automated batch analysis with CSV output and comparison images
- Error metrics: MSE and MAE per pixel and totals

---

## Requirements

- **g++** with C++17 support
- **Python 3** (for plotting scripts)
- No binaries or images included in submission

---

## Compilation
```bash
g++ -std=c++17 -O2 main.cpp -o YourProgram
```

---

## Usage

### 1. Single Image Processing
Process one image with specific parameters:
```bash
./YourProgram <image.rgb> <S> <Q> <M> [E]
```

**Example:**
```bash
./YourProgram ../sample_images/test1_512x512.rgb 1.0 11 256 1
```

**Parameters:**
- `S`: Scale factor (0 < S ≤ 1)
- `Q`: Total bits across RGB (1-24)
- `M`: Quantization mode
  - `-1` = Uniform quantization
  - `0-255` = Histogram-based quantization
  - `256` = Lloyd-Max optimal quantization
- `E`: (Optional) Extra credit flag
  - `E=1` enables optimal bit-split search

---

### 2. Analyze Folder
Analyzes all `.rgb` files in a folder and generates `analysis_results.csv`:
```bash
./YourProgram --analyze <folder_with_rgb_files>
```

**Example:**
```bash
./YourProgram --analyze ../sample_images
```

---

### 3. Generate Comparison Images
Creates side-by-side comparison images (uniform/log/optimal) for a specific Q value:
```bash
./YourProgram --generate_images <folder_with_rgb_files> <Q>
```

**Example:**
```bash
./YourProgram --generate_images ../sample_images 6
```

---

### 4. Extra Credit Exhaustive Analysis
Runs all Q values (1-24) with exhaustive bit-split optimization:
```bash
./YourProgram --extra <folder_with_rgb_files>
```

**Example:**
```bash
./YourProgram --extra ../sample_images
```

Produces:
- `extra_credit_analysis.csv` (detailed results)
- `out_images/` folder with all quantized PPM images

---

### 5. Batch Mode
Process one image with multiple Q and M combinations:
```bash
./YourProgram --batch <image.rgb> <S> "Q1,Q2,..." "M1,M2,..." [E]
```

**Example:**
```bash
./YourProgram --batch ../sample_images/test1_512x512.rgb 1.0 "3,6,9,12" "-1,128,256" 1
```

---

## Quick Start (Step-by-Step)
```bash
# 1. Compile
g++ -std=c++17 -O2 main.cpp -o YourProgram

# 2. Analyze all images in folder
./YourProgram --analyze ../sample_images

# 3. Generate comparison images at Q=6
./YourProgram --generate_images ../sample_images 6

# 4. Process single image with optimal bit allocation
./YourProgram ../sample_images/test1_512x512.rgb 1.0 11 256 1

# 5. Plot analysis results
python plot_analysis_results.py analysis_results.csv plots/plot

# 6. Run extra credit exhaustive analysis
./YourProgram --extra ../sample_images

# 7. Generate plots from extra credit results
python plot_extra_credit.py

# 8. Convert all PPM files
python convert_all_ppm.py
```

---

## Output Files

| File/Folder | Description |
|-------------|-------------|
| `analysis_results.csv` | Aggregated MSE/MAE results from `--analyze` |
| `extra_credit_analysis.csv` | Exhaustive bit-split optimization results |
| `out_images/` | PPM images from extra credit runs |
| `out_<S>_<Q>_<M>.ppm` / `.rgb` | Individual run outputs |
| `errors_<S>_<Q>_<M>.csv` | Per-run error metrics |
| `plots/` | Generated visualization plots (from Python scripts) |

---

## Plotting (Optional)

Visualize results using the provided Python scripts:
```bash
python plot_extra_credit.py
```

Reads `extra_credit_analysis.csv` and generates plots in the `plots/` folder.

---

## Implementation Notes

- **Extra Credit**: Implemented. Use `E=1` parameter or `--extra` mode for optimal per-channel bit allocation
- **No Binaries**: Do not submit compiled executables or generated images
- **Source Only**: Submit `main.cpp`, Python scripts, README.md, and optional Makefile

---

## Contact

*gaurvi.i.vishnoi@gmail.com*

---

## License

Academic project - not licensed for redistribution.