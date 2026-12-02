import pandas as pd
import xarray as xr 
import numpy as np 
import pandas as pd 
import matplotlib.pyplot as plt 


#df = pd.DataFrame({    "X": X,    "Y": Y,    "Z": Z,    "G": G})

#df.to_csv("output.csv", index=False)


ds_msl = xr.open_dataset("data/msl_monthly.nc") # Open the monthly sea-level pressure data file

msl = ds_msl["msl"].values # Extract the pressure numbers from the file
time = ds_msl["time"].values # Extract the list of dates/times from the file
lat = ds_msl["latitude"].values # Extract the latitude coordinates (North-South positions)
long = ds_msl["longitude"].values # Extract the longitude coordinates (East-West positions)

ds_sst = xr.open_dataset("data/sst_monthly.nc") # Open the monthly sea-surface temperature data file
ds_u10 = xr.open_dataset("data/u10_monthly.nc") # Open the monthly East-West wind speed data file
ds_v10 = xr.open_dataset("data/v10_monthly.nc") # Open the monthly North-South wind speed data file

sst = ds_sst["sst"].values # Extract the sea-surface temperature numbers
u10 = ds_u10["u10"].values # Extract the East-West wind speed numbers
v10 = ds_v10["v10"].values # Extract the North-South wind speed numbers

times = np.array([]) # Create an empty list for times
lats = np.array([]) # Create an empty list for latitudes
longs = np.array([]) # Create an empty list for longitudes

msl_raw = np.array(msl) # Convert pressure data into a standard number grid
sst_raw = np.array(sst) # Convert temperature data into a standard number grid
u10_raw = np.array(u10) # Convert East-West wind data into a standard number grid
v10_raw = np.array(v10) # Convert North-South wind data into a standard number grid


ds = xr.Dataset({ # Combine all four weather variables into one unified dataset
    "msl": (("time", "latitude", "longitude"), msl_raw), # Add pressure organized by time, latitude, and longitude
    "sst": (("time", "latitude", "longitude"), sst_raw), # Add temperature organized by time, latitude, and longitude
    "u10": (("time", "latitude", "longitude"), u10_raw), # Add East-West wind organized by time, latitude, and longitude
    "v10": (("time", "latitude", "longitude"), v10_raw) # Add North-South wind organized by time, latitude, and longitude
}, coords={ # Attach the coordinate labels to the dataset
    "time": time, # Label the time axis with the extracted dates
    "latitude": lat, # Label the latitude axis with the extracted latitudes
    "longitude": long # Label the longitude axis with the extracted longitudes
})


print(ds) # Display a summary of the combined dataset on the screen



fields = ["sst", "msl", "u10", "v10"] # List the four weather variable names we want to process
df = ds.to_dataframe().reset_index() # Convert the 3D scientific dataset into a flat, spreadsheet-style table
coordFiltered_DF = df[(df["latitude"].between(-30, 30)) & (df["longitude"].between(100, 290))] # Filter the table to keep only locations in the tropical Pacific region

pairs = {} # Create an empty dictionary to store grouped two-month data
latPositions = [] # Create an empty list to track latitude positions
longPositions = [] # Create an empty list to track longitude positions

print("DONE part 1") # Print a progress message showing Part 1 is finished





# the main loop for construcitng the monthly pairs
for idx, itm in enumerate(time): # Loop through every month in the timeline one by one
    if idx != 0: # Skip the very first month because there is no previous month to pair it with
        thisMonthIdx = idx # Store the position number of the current month
        lastMonthIdx = idx - 1 # Store the position number of the previous month

        thisMonth = str(time[thisMonthIdx]) # Convert the current month's date into readable text
        lastMonth = str(time[lastMonthIdx]) # Convert the previous month's date into readable text

        # creating ID taag
        tmCh = thisMonth[5:7] # Extract the 2-digit month number (e.g., "02") from the current date
        lmCh = lastMonth[5:7] # Extract the 2-digit month number (e.g., "01") from the previous date
        ID = lmCh + "-" + tmCh # Combine them into a pair label like "01-02" (Jan-Feb)

        lastMonthDF = coordFiltered_DF[coordFiltered_DF["time"] == time[lastMonthIdx]].set_index(["latitude", "longitude"]) # Get all location data for the previous month
        thisMonthDF = coordFiltered_DF[coordFiltered_DF["time"] == time[thisMonthIdx]].set_index(["latitude", "longitude"]) # Get all location data for the current month

        # Match geographical coordinates between the two months
        lastMonthDF, thisMonthDF = lastMonthDF.align(thisMonthDF, join="inner") # Keep only map locations that exist in both months

        # average of the two months
        pairDF = (lastMonthDF[fields] + thisMonthDF[fields]) / 2 # Calculate the average weather values across the two consecutive months

        # Keep only locations with valid data for all four variables
        #validMask = np.isfinite(pairDF[fields]).all(axis=1)
        #pairDF = pairDF.loc[validMask]

        # Extract coordinates in the same order as the data
        lats = pairDF.index.get_level_values("latitude").to_numpy() # Get the list of latitudes for these matched locations
        longs = pairDF.index.get_level_values("longitude").to_numpy() # Get the list of longitudes for these matched locations

        # Arrange the four variables into consecutive column blocks
        row = np.concatenate([pairDF[field].to_numpy() for field in fields]) # Line up all four weather variables side-by-side into one long row of numbers

        # Create column labels in the same order as the data
        positions = [f"{field} - {lat} - {lon}" for field in fields for lat, lon in zip(lats, longs)] # Create descriptive column headers showing variable, latitude, and longitude

        # now storing the data in the pair dictionary
        # appears complicated, but is simply ensuring that the lat/long coordinates are still linked together in the right order
        if ID not in pairs: # Check if this month-pair (e.g., "01-02") is being seen for the first time
            pairs[ID] = (lats, longs, [row], positions) # Save the coordinates, first row of data, and column headers under this month-pair ID

#            pairs[ID] = (lats + newLats, longs + newLongs, rows + row)
        else: # If this month-pair already exists from an earlier year
            oldLats, oldLongs, rows, oldPositions = pairs[ID] # Retrieve the previously saved coordinates, data rows, and headers

            # Retain only coordinates shared with the existing matrix
            commonCoords = set(zip(oldLats, oldLongs)) & set(zip(lats, longs)) # Find map locations that exist in both the old years and this new year

            coords = [(lat, lon) for lat, lon in zip(oldLats, oldLongs) if (lat, lon) in commonCoords] # Build a clean list of those shared map locations

            oldIndices = [i for i, coord in enumerate(zip(oldLats, oldLongs)) if coord in commonCoords] # Find the position numbers of shared locations in the old data
            newIndices = [i for i, coord in enumerate(zip(lats, longs)) if coord in commonCoords] # Find the position numbers of shared locations in the new data

            N = len(oldLats) # Count how many locations were in the old data

            oldRows = [np.concatenate([r[j*N + np.array(oldIndices)] for j in range(4)]) for r in rows] # Filter previous years' data rows so they only keep the shared locations
            newRow = np.concatenate([pairDF[field].to_numpy()[newIndices] for field in fields]) # Filter this year's new data row so it only keeps the shared locations

            # Update the column labels using the same coordinate filtering
            oldPositions = [oldPositions[j*N + i] for j in range(4) for i in oldIndices] # Filter the column headers to match the shared locations

            # adding this to the pair ID
            pairs[ID] = (np.array([c[0] for c in coords]), np.array([c[1] for c in coords]), oldRows + [newRow], oldPositions) # Update the saved entry with the aligned coordinates, all years' rows, and updated headers

# Convert each list of rows into a 2D NumPy matrix
for ID in pairs: # Loop through each month-pair group (e.g., "01-02", "02-03")
    lats, longs, rows, positions = pairs[ID] # Unpack the saved items for this month-pair
    pairs[ID] = (lats, longs, np.vstack(rows), positions) # Stack all yearly rows into a single 2D table (matrix)
print("DONE part 2") # Print a progress message showing Part 2 is finished



# Calculating averages, anomalies, then replacing the output
for ID in pairs: # Loop through each month-pair table
    lats, longs, MATX, positions = pairs[ID] # Unpack the coordinates, data table, and headers

    #filtering teh nan columns
    validColumns = ~np.isnan(MATX).all(axis=0) # Identify columns that actually contain numbers (ignoring completely empty columns)
    MATX = MATX[:, validColumns] # Remove completely empty columns from the data table
    positions = np.array(positions)[validColumns] # Remove the matching headers for those empty columns

    # Calcuating the means, ensuring no nans are still rpesent 
    meanS = np.nanmean(MATX, axis=0) # Calculate the multi-year average for each column (ignoring any missing values)

    # Calculating the anomalies
    newOut = MATX - meanS # Subtract the multi-year average from each year to find the "anomaly" (how unusual that year was)

    pairs[ID] = (lats, longs, newOut, positions) # Save the anomaly values back into the dictionary
print("DONE part 3") # Print a progress message showing Part 3 is finished


# saving the data into the csv files
for k, v in pairs.items(): # Loop through each month-pair ("k") and its stored data ("v")
    LATs = v[0] # Get the latitude list
    LONGs = v[1] # Get the longitude list
    MATX = np.array(v[2]) # Get the anomaly data table

    np.savetxt(f"{k}_data.csv", MATX, delimiter=",",    header=",".join(positions), comments="", fmt="%f") # Save the anomaly data table as a CSV spreadsheet file

    coords = np.column_stack((LATs, LONGs)) # Pair the latitudes and longitudes side-by-side into two columns
    np.savetxt(f"{k}_coords.csv", coords, delimiter=",", fmt="%f", header="latitude,longitude", comments="") # Save the latitude and longitude pairs into a separate CSV file
print("DONE part 4") # Print a final message showing all files are saved