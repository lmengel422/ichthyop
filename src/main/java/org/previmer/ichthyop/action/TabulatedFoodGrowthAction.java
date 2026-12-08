/*
 * ICHTHYOP, a Lagrangian tool for simulating ichthyoplankton dynamics.
 * Copyright (C) IRD (Institut de Recherche pour le Developpement) 2006-2020.
 * Distributed under the GNU General Public License, version 3 or later.
 * See the LICENSE file for details.
 */
package org.previmer.ichthyop.action;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.previmer.ichthyop.io.BlockType;
import org.previmer.ichthyop.io.LengthTracker;
import org.previmer.ichthyop.io.StageTracker;
import org.previmer.ichthyop.particle.IParticle;
import org.previmer.ichthyop.particle.LengthParticleLayer;
import org.previmer.ichthyop.particle.StageParticleLayer;
import org.previmer.ichthyop.stage.LengthStage;
import org.previmer.ichthyop.util.Constant;

/**
 * Species-specific, food-limited growth in shell length:
 * <pre>
 * L(t + dt) = L(t) + m * G(T) * F^n / (K_F^n + F^n) * dt / 86400
 * </pre>
 * L is in mm, dt in seconds, and G(T) in mm/day. G(T) is interpolated
 * linearly from a species-specific CSV with columns temperature_c,growth_mm_day.
 * Growth pauses below the coldest tabulated temperature or when temperature is
 * non-finite. Above the warmest tabulated temperature, the last listed rate is
 * used without extrapolation. These are growth rules, not lethal limits.
 * F and K_F must use the same concentration
 * units: mmol N/m3 for phytoplankton_n or mg chlorophyll/m3 for chlorophyll.
 * No conversion between these food bases is performed.
 *
 * <p>Uses the existing action.growth.phyto XML block, including its
 * growth_curve_file, initial_length_mm, growth_multiplier, temperature_field,
 * food_mode (field or none), food_field, food_basis, food_half_saturation,
 * food_exponent, stage_tags, stage_thresholds and optional tracker flags.
 * Relative CSV paths are resolved beside the simulation configuration file.
 * The block key is supplied here so no new action properties file is needed.
 *
 * <p>The temperature table and food response must be calibrated per species.
 * The Pacific oyster starting hypothesis discussed for this action draws on
 * Rico-Villa et al., doi:10.1016/j.aquaculture.2008.10.054 and
 * doi:10.1016/j.aquaculture.2010.04.018; this combined equation is a proposed
 * parameterization, not a directly validated equation from those papers.
 * This action updates length and stage only; it does not add starvation
 * mortality or change other actions' growth-enablement checks.
 */
public class TabulatedFoodGrowthAction extends AbstractAction {

    private static final String BLOCK_KEY = "action.growth.phyto";
    private String temperatureField;
    private String foodField;
    private boolean foodLimited;
    private double initialLength;
    private double multiplier;
    private double halfSaturation;
    private double exponent;
    private double[] temperatures;
    private double[] growthRates;
    private LengthStage lengthStage;

    // AbstractAction normally obtains this binding from a separate .properties
    // resource. Keep all parameter lookups in this file instead.
    @Override
    public String getBlockKey() {
        return BLOCK_KEY;
    }

    @Override
    public String getParameter(String key) {
        return getSimulationManager().getParameterManager()
                .getParameter(BlockType.ACTION, BLOCK_KEY, key);
    }

    @Override
    public String[] getListParameter(String key) {
        return getSimulationManager().getParameterManager()
                .getListParameter(BlockType.ACTION, BLOCK_KEY, key);
    }

    @Override
    public boolean isEnabled() {
        return getSimulationManager().getActionManager().isEnabled(BLOCK_KEY);
    }

    @Override
    public void loadParameters() throws Exception {
        temperatureField = getParameter("temperature_field");
        initialLength = nonnegativeParameter("initial_length_mm");
        multiplier = nonnegativeParameter("growth_multiplier");
        String foodMode = getParameter("food_mode").trim();
        if (!foodMode.equals("field") && !foodMode.equals("none")) {
            throw new IllegalArgumentException("food_mode must be field or none.");
        }
        foodLimited = foodMode.equals("field");
        if (foodLimited) {
            foodField = getParameter("food_field");
            String foodBasis = getParameter("food_basis").trim();
            if (!foodBasis.equals("phytoplankton_n") && !foodBasis.equals("chlorophyll")) {
                throw new IllegalArgumentException("food_basis must be phytoplankton_n or chlorophyll.");
            }
            halfSaturation = nonnegativeParameter("food_half_saturation");
            exponent = nonnegativeParameter("food_exponent");
            if (halfSaturation == 0 || exponent == 0) {
                throw new IllegalArgumentException("food_half_saturation and food_exponent must be positive.");
            }
        }
        if (getSimulationManager().getTimeManager().get_dt() <= 0) {
            throw new IllegalArgumentException("Phyto growth requires a positive forward time step.");
        }

        Path curve = Path.of(getParameter("growth_curve_file").trim());
        if (!curve.isAbsolute()) {
            Path config = getSimulationManager().getParameterManager()
                    .getConfigurationFile().getFile().toPath().toAbsolutePath();
            curve = config.getParent().resolve(curve);
        }
        readGrowthCurve(curve.normalize());

        lengthStage = new LengthStage(BlockType.ACTION, BLOCK_KEY);
        lengthStage.init();
        getSimulationManager().getDataset().requireVariable(temperatureField, getClass());
        if (foodLimited) {
            getSimulationManager().getDataset().requireVariable(foodField, getClass());
        }
        if (isNull("length_tracker") || Boolean.parseBoolean(getParameter("length_tracker"))) {
            getSimulationManager().getOutputManager().addPredefinedTracker(LengthTracker.class);
        }
        if (isNull("stage_tracker") || Boolean.parseBoolean(getParameter("stage_tracker"))) {
            getSimulationManager().getOutputManager().addPredefinedTracker(StageTracker.class);
        }
    }

    @Override
    public void init(IParticle particle) {
        LengthParticleLayer length = (LengthParticleLayer) particle.getLayer(LengthParticleLayer.class);
        length.setLength(initialLength);
        StageParticleLayer stage = (StageParticleLayer) particle.getLayer(StageParticleLayer.class);
        stage.setStage(lengthStage.getStage((float) initialLength));
    }

    @Override
    public void execute(IParticle particle) {
        if (!particle.isLiving()) {
            return;
        }
        double time = getSimulationManager().getTimeManager().getTime();
        double temperature = getSimulationManager().getDataset()
                .get(temperatureField, particle.getGridCoordinates(), time).doubleValue();
        double food = foodLimited ? getSimulationManager().getDataset()
                .get(foodField, particle.getGridCoordinates(), time).doubleValue() : 0;
        try {
            double referenceRate = interpolateGrowth(temperature, temperatures, growthRates);
            double response = foodLimited ? foodResponse(food, halfSaturation, exponent) : 1;
            double dtDays = (double) getSimulationManager().getTimeManager().get_dt() / Constant.ONE_DAY;
            double increment = multiplier * referenceRate * response * dtDays;
            if (!Double.isFinite(increment)) {
                throw new IllegalArgumentException("Non-finite length increment.");
            }
            LengthParticleLayer length = (LengthParticleLayer) particle.getLayer(LengthParticleLayer.class);
            length.incrementLength(increment);
            StageParticleLayer stage = (StageParticleLayer) particle.getLayer(StageParticleLayer.class);
            stage.setStage(lengthStage.getStage((float) length.getLength()));
        } catch (IllegalArgumentException ex) {
            throw new IllegalArgumentException("Phyto growth: particle " + particle.getIndex()
                    + ", time " + time + ": " + ex.getMessage(), ex);
        }
    }

    private double nonnegativeParameter(String key) {
        double value = Double.parseDouble(getParameter(key));
        if (!Double.isFinite(value) || value < 0) {
            throw new IllegalArgumentException(key + " must be finite and nonnegative.");
        }
        return value;
    }

    private void readGrowthCurve(Path curve) throws IOException {
        List<String> lines = Files.readAllLines(curve, StandardCharsets.UTF_8);
        if (lines.isEmpty() || !lines.get(0).replace("\uFEFF", "").trim()
                .equals("temperature_c,growth_mm_day")) {
            throw new IOException("Expected CSV header temperature_c,growth_mm_day in " + curve);
        }
        List<Double> temp = new ArrayList<>();
        List<Double> rates = new ArrayList<>();
        for (int row = 1; row < lines.size(); row++) {
            if (lines.get(row).trim().isEmpty()) {
                continue;
            }
            try {
                String[] fields = lines.get(row).split(",", -1);
                if (fields.length != 2) {
                    throw new IllegalArgumentException("Expected two columns.");
                }
                double t = Double.parseDouble(fields[0].trim());
                double g = Double.parseDouble(fields[1].trim());
                if (!Double.isFinite(t) || t <= -273.15 || !Double.isFinite(g) || g < 0
                        || (!temp.isEmpty() && t <= temp.get(temp.size() - 1))) {
                    throw new IllegalArgumentException("Temperatures must increase and rates must be nonnegative; all values must be finite.");
                }
                temp.add(t);
                rates.add(g);
            } catch (IllegalArgumentException ex) {
                throw new IOException("Invalid growth CSV " + curve + ", line " + (row + 1), ex);
            }
        }
        if (temp.size() < 2) {
            throw new IOException("Growth CSV needs at least two temperature/rate rows: " + curve);
        }
        temperatures = temp.stream().mapToDouble(Double::doubleValue).toArray();
        growthRates = rates.stream().mapToDouble(Double::doubleValue).toArray();
    }

    static double interpolateGrowth(double temperature, double[] temperatures, double[] rates) {
        // Like LinearGrowthAction, missing temperature gives no growth.
        // A cold particle remains alive and resumes growth on reaching warmer water.
        if (!Double.isFinite(temperature) || temperature < temperatures[0]) {
            return 0;
        }
        // The table does not establish a warm lethal limit or justify extrapolation.
        if (temperature >= temperatures[temperatures.length - 1]) {
            return rates[rates.length - 1];
        }
        int index = Arrays.binarySearch(temperatures, temperature);
        if (index >= 0) {
            return rates[index];
        }
        int upper = -index - 1;
        int lower = upper - 1;
        double fraction = (temperature - temperatures[lower]) / (temperatures[upper] - temperatures[lower]);
        return (1 - fraction) * rates[lower] + fraction * rates[upper];
    }

    static double foodResponse(double food, double halfSaturation, double exponent) {
        if (!Double.isFinite(food) || food < 0) {
            throw new IllegalArgumentException("Food must be finite and nonnegative: " + food);
        }
        if (food == 0) {
            return 0;
        }
        // Log-space Hill response avoids overflow when raising F and K_F to n.
        double logRatio = exponent * (Math.log(halfSaturation) - Math.log(food));
        return 1 / (1 + Math.exp(logRatio));
    }
}
