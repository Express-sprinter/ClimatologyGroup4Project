import pandas as pd
import xarray as xr
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


#df = pd.DataFrame({    "X": X,    "Y": Y,    "Z": Z,    "G": G})

#df.to_csv("output.csv", index=False)


ds_msl = xr.open_dataset("data/msl_monthly.nc")

msl = ds_msl["msl"].values
time = ds_msl["time"].values
lat = ds_msl["latitude"].values
long = ds_msl["longitude"].values

ds_sst = xr.open_dataset("data/sst_monthly.nc")
ds_u10 = xr.open_dataset("data/u10_monthly.nc")
ds_v10 = xr.open_dataset("data/v10_monthly.nc")

sst = ds_sst["sst"].values
u10 = ds_u10["u10"].values
v10 = ds_v10["v10"].values

times = np.array([])
lats = np.array([])
longs = np.array([])

msl_raw = np.array(msl)
sst_raw = np.array(sst)
u10_raw = np.array(u10)
v10_raw = np.array(v10)


ds = xr.Dataset({
    "msl": (("time", "latitude", "longitude"), msl_raw),
    "sst": (("time", "latitude", "longitude"), sst_raw),
    "u10": (("time", "latitude", "longitude"), u10_raw),
    "v10": (("time", "latitude", "longitude"), v10_raw)
}, coords={
    "time": time,
    "latitude": lat,
    "longitude": long
})


print(ds)



fields = ["sst", "msl", "u10", "v10"]
df = ds.to_dataframe().reset_index()
coordFiltered_DF = df[(df["latitude"].between(-30, 30)) & (df["longitude"].between(100, 290))]

pairs = {}
latPositions = []
longPositions = []

print("DONE part 1")





# the main loop for construcitng the monthly pairs
for idx, itm in enumerate(time):
    if idx != 0: # Ie, skipping teh first one ONLY
        thisMonthIdx = idx
        lastMonthIdx = idx - 1

        thisMonth = str(time[thisMonthIdx])
        lastMonth = str(time[lastMonthIdx])

        # creating ID taag
        tmCh = thisMonth[5:7]
        lmCh = lastMonth[5:7]
        ID = lmCh + "-" + tmCh

        lastMonthDF = coordFiltered_DF[coordFiltered_DF["time"] == time[lastMonthIdx]].set_index(["latitude", "longitude"])
        thisMonthDF = coordFiltered_DF[coordFiltered_DF["time"] == time[thisMonthIdx]].set_index(["latitude", "longitude"])

        # Match geographical coordinates between the two months
        lastMonthDF, thisMonthDF = lastMonthDF.align(thisMonthDF, join="inner")

        # average of the two months
        pairDF = (lastMonthDF[fields] + thisMonthDF[fields]) / 2

        # Keep only locations with valid data for all four variables
        #validMask = np.isfinite(pairDF[fields]).all(axis=1)
        #pairDF = pairDF.loc[validMask]

        # Extract coordinates in the same order as the data
        lats = pairDF.index.get_level_values("latitude").to_numpy()
        longs = pairDF.index.get_level_values("longitude").to_numpy()

        # Arrange the four variables into consecutive column blocks
        row = np.concatenate([pairDF[field].to_numpy() for field in fields])

        # Create column labels in the same order as the data
        positions = [f"{field} - {lat} - {lon}" for field in fields for lat, lon in zip(lats, longs)]

        # now storing the data in the pair dictionary
        # appears complicated, but is simply ensuring that the lat/long coordinates are still linked together in the right order
        if ID not in pairs:
            pairs[ID] = (lats, longs, [row], positions)

#            pairs[ID] = (lats + newLats, longs + newLongs, rows + row)
        else:
            oldLats, oldLongs, rows, oldPositions = pairs[ID]

            # Retain only coordinates shared with the existing matrix
            commonCoords = set(zip(oldLats, oldLongs)) & set(zip(lats, longs))

            coords = [(lat, lon) for lat, lon in zip(oldLats, oldLongs) if (lat, lon) in commonCoords]

            oldIndices = [i for i, coord in enumerate(zip(oldLats, oldLongs)) if coord in commonCoords]
            newIndices = [i for i, coord in enumerate(zip(lats, longs)) if coord in commonCoords]

            N = len(oldLats)

            oldRows = [np.concatenate([r[j*N + np.array(oldIndices)] for j in range(4)]) for r in rows]
            newRow = np.concatenate([pairDF[field].to_numpy()[newIndices] for field in fields])

            # Update the column labels using the same coordinate filtering
            oldPositions = [oldPositions[j*N + i] for j in range(4) for i in oldIndices]

            # adding this to the pair ID
            pairs[ID] = (np.array([c[0] for c in coords]), np.array([c[1] for c in coords]), oldRows + [newRow], oldPositions)

# Convert each list of rows into a 2D NumPy matrix
for ID in pairs:
    lats, longs, rows, positions = pairs[ID]
    pairs[ID] = (lats, longs, np.vstack(rows), positions)
print("DONE part 2")



# Calculating averages, anomalies, then replacing the output
for ID in pairs:
    lats, longs, MATX, positions = pairs[ID]

    #filtering teh nan columns
    validColumns = ~np.isnan(MATX).all(axis=0)
    MATX = MATX[:, validColumns]
    positions = np.array(positions)[validColumns]

    # Calcuating the means, ensuring no nans are still rpesent 
    meanS = np.nanmean(MATX, axis=0)

    # Calculating the anomalies
    newOut = MATX - meanS

    pairs[ID] = (lats, longs, newOut, positions)
print("DONE part 3")


# saving the data into the csv files
for k, v in pairs.items():
    LATs = v[0]
    LONGs = v[1]
    MATX = np.array(v[2])

    np.savetxt(f"{k}_data.csv", MATX, delimiter=",",    header=",".join(positions), comments="", fmt="%f")

    coords = np.column_stack((LATs, LONGs))
    np.savetxt(f"{k}_coords.csv", coords, delimiter=",", fmt="%f", header="latitude,longitude", comments="")
print("DONE part 4")