# ElectricDriveComponents

Building blocks for permanent-magnet motor drives in [Dyad](https://help.juliahub.com/dyad):
a d/q motor, an averaged inverter with losses, field-oriented control, field weakening and
the mechanical parts that usually follow the shaft.

The library is made for system models: how a drive behaves inside an actuator or a vehicle,
over seconds or minutes. The inverter is averaged over each switching period, so the solver
doesn't have to resolve the PWM.

## What's inside

| Component | Purpose |
|---|---|
| `PMSM` | Permanent-magnet synchronous motor, surface or interior magnets, with optional iron loss |
| `AveragedInverter` | Three-phase inverter with a voltage limit and an `IGBT`, `SiC` or lossless loss model |
| `CurrentReference` | Torque request to d/q currents: least current per torque, then field weakening, within current, voltage and power limits |
| `FieldWeakeningReference` | Field weakening for surface-magnet motors, which normally run with `i_d = 0`. Plain algebra, so it suits code generation |
| `DQCurrentController` | Continuous d/q current controller with decoupling, a circular voltage limit and anti-windup |
| `DigitalDQCurrentController` | The same controller sampled every `Ts`, with a one-sample computing delay. `DiscreteDQCurrentController` is the clocked core |
| `CurrentControlledPMSM` | Motor, inverter and current controller connected, with d/q current references as inputs |
| `PMSMDrive` | `CurrentReference` and `CurrentControlledPMSM` connected into a torque-controlled drive |
| `Clarke`, `InverseClarke`, `Park`, `InversePark` | Reference-frame transforms |
| `DQCurrentSensor`, `DQVoltageSource`, `DQPort` | Measurement, source and connector in the d/q frame |
| `LossyGear` | Gear with the same efficiency in both power directions |
| `LeadScrewDriveTrain`, `Friction` | Gearbox, lead screw and carriage, with selectable friction laws |

## Conventions

- Voltages and currents are **peak phase values** (amplitude-invariant transforms). Power is
  `1.5*(v_d*i_d + v_q*i_q)`.
- The magnet flux lies on the d axis. Field weakening uses negative `i_d`.
- Positive `i_q` gives positive torque on the shaft.
- The phase-voltage limit is `m_max*v_dc/sqrt(3)`, with `m_max = 0.95` by default.

## A first model

```dyad
component MyDrive
  battery_voltage = BlockComponents.Sources.Constant(k = 270)
  battery = ElectricalComponents.Analog.Sources.VoltageSource()
  ground = ElectricalComponents.Analog.Basic.Ground()
  torque = BlockComponents.Sources.Step(height = 3.5, start_time = 0.01)
  drive = ElectricDriveComponents.PMSMDrive()
  load = RotationalComponents.Components.Inertia(J = 1e-3)
  fixed = RotationalComponents.Components.Fixed()
relations
  initial load.phi = 0
  initial load.w = 0
  connect(battery_voltage.y, battery.V)
  connect(battery.p, drive.dc_p)
  connect(battery.n, drive.dc_n, ground.g)
  connect(torque.y, drive.tau_ref)
  connect(drive.shaft, load.spline_a)
  connect(drive.housing, fixed.spline)
end
```

This is `Examples.FirstDrive` in the library; run it with
`ElectricDriveComponents.Examples.FirstDriveTransient()`. Change one line to swap the inverter, for example
`PMSMDrive(inverter_loss = ElectricDriveComponents.InverterLossModel.SiC())`.

## How it is checked

| Part | Checked against |
|---|---|
| `PMSM` | The open-source simulator [motulator](https://github.com/Aalto-Electric-Drives/motulator) (MIT licence), for a voltage step on its published 2.2 kW interior-magnet motor. Largest difference below 1e-6 A |
| `CurrentReference` | An exhaustive search over the d/q plane: 198 operating points for two motors, motoring and braking |
| `AveragedInverter` losses | Device losses integrated over the current waveform |
| `PMSMDrive` | Energy balance of a full-torque run-up past the voltage limit; the digital controller against the continuous one |
| `LossyGear`, `Friction`, transforms | Hand calculations |

These checks show that the equations are implemented correctly. They aren't a comparison with
a real drive.

## Limits

Not included: PWM ripple, dead time, overmodulation, magnetic saturation, temperature effects
and sensor errors. The default loss values are placeholders. Replace them with values from a
datasheet before you draw conclusions from them. A model that contains
`DigitalDQCurrentController` can't be linearized; use the continuous controller for that.

## Develop

Needs Dyad 3.6. Edit only the files in `dyad/`; `generated/` is compiler output.

```sh
dyad compile .
julia +dyad-3.6.0 --project=. -e 'using Pkg; Pkg.test()'
```

`TEST_GROUP=Reference`, `Physics` or `Generated` runs one part of the tests.
`test/reference/pmsm_voltage_step.py` regenerates the motulator data.

`LeadScrewDriveTrain` and `Friction` come from
[LinearActuatorSystem](https://github.com/DyadLang/LinearActuatorSystem).
