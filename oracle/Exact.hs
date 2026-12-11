module Main (main) where

import Data.Bits (bit, testBit)
import Data.List (intercalate, isSuffixOf)
import System.Environment (getArgs)

data Model = Model
  { modelSize :: Int,
    modelBonds :: [(Int, Int, Double)],
    modelFields :: [Double]
  }

data Case = Case
  { caseId :: String,
    caseModel :: Model,
    caseTemperature :: Double
  }

data Builder = Builder
  { builderSquare :: Maybe (Int, Int),
    builderSites :: Maybe Int,
    builderCoupling :: Double,
    builderField :: Double,
    builderOverrides :: [(Int, Double)],
    builderEdges :: [(Int, Int, Double)],
    builderTemperature :: Maybe Double
  }

emptyBuilder :: Builder
emptyBuilder = Builder Nothing Nothing 1.0 0.0 [] [] Nothing

applyDirective :: Builder -> [String] -> Builder
applyDirective builder tokens = case tokens of
  ["square", width, height] -> builder {builderSquare = Just (read width, read height)}
  ["sites", size] -> builder {builderSites = Just (read size)}
  ["coupling", value] -> builder {builderCoupling = read value}
  ["field", value] -> builder {builderField = read value}
  ["field", index, value] ->
    builder {builderOverrides = (read index, read value) : builderOverrides builder}
  ["edge", a, b, value] ->
    builder {builderEdges = (read a, read b, read value) : builderEdges builder}
  ["temperature", value] -> builder {builderTemperature = Just (read value)}
  [] -> builder
  _ -> error ("invalid directive: " ++ unwords tokens)

setField :: Int -> (Int, Double) -> [Double] -> [Double]
setField size (index, value) fields
  | index < 0 || index >= size = error "field site outside graph"
  | otherwise = take index fields ++ [value] ++ drop (index + 1) fields

fieldsFor :: Builder -> Int -> [Double]
fieldsFor builder size =
  foldl
    (flip (setField size))
    (replicate size (builderField builder))
    (reverse (builderOverrides builder))

squareBonds :: Int -> Int -> Double -> [(Int, Int, Double)]
squareBonds width height coupling =
  concat
    [ [(index, right, coupling), (index, down, coupling)]
    | y <- [0 .. height - 1],
      x <- [0 .. width - 1],
      let index = x + y * width,
      let right = ((x + 1) `mod` width) + y * width,
      let down = x + ((y + 1) `mod` height) * width
    ]

finalize :: String -> Builder -> Case
finalize name builder = case (builderSquare builder, builderSites builder, builderTemperature builder) of
  (Just _, Just _, _) -> error "use only one of square or sites"
  (_, _, Nothing) -> error (name ++ ": missing temperature")
  (Just (width, height), Nothing, Just temperature) ->
    let size = width * height
     in Case
          name
          (Model size (squareBonds width height (builderCoupling builder)) (fieldsFor builder size))
          temperature
  (Nothing, Just size, Just temperature) ->
    Case
      name
      (Model size (reverse (builderEdges builder)) (fieldsFor builder size))
      temperature
  (Nothing, Nothing, Just _) -> error (name ++ ": missing square or sites")

baseName :: String -> String
baseName path = reverse (takeWhile (/= '/') (reverse path))

fileCaseId :: String -> String
fileCaseId path
  | ".model" `isSuffixOf` base = take (length base - length ".model") base
  | otherwise = base
  where
    base = baseName path

parseCase :: String -> String -> Case
parseCase name content =
  finalize name (foldl applyDirective emptyBuilder directives)
  where
    withoutComment = takeWhile (/= '#')
    directives = filter (not . null) (map (words . withoutComment) (lines content))

loadCase :: String -> IO Case
loadCase path = do
  content <- readFile path
  pure (parseCase (fileCaseId path) content)

spinsFor :: Int -> Int -> [Int]
spinsFor size configuration =
  [if testBit configuration index then 1 else -1 | index <- [0 .. size - 1]]

energy :: Model -> [Int] -> Double
energy model spins = bondEnergy + fieldEnergy
  where
    bondEnergy = negate (sum [coupling * fromIntegral (spins !! a * spins !! b) | (a, b, coupling) <- modelBonds model])
    fieldEnergy = negate (sum (zipWith (\field spin -> field * fromIntegral spin) (modelFields model) spins))

average :: [Double] -> [Double] -> Double
average weights values = sum (zipWith (*) weights values) / sum weights

observables :: Case -> [String]
observables testCase =
  map show
    [ partitionFunction,
      meanEnergy,
      meanEnergySquared,
      meanMagnetization,
      meanMagnetizationSquared,
      meanAbsoluteMagnetization
    ]
  where
    model = caseModel testCase
    temperature = caseTemperature testCase
    size = modelSize model
    configurations = [spinsFor size configuration | configuration <- [0 .. bit size - 1]]
    energies = map (energy model) configurations
    magnetizations = map (fromIntegral . sum) configurations
    minimumEnergy = minimum energies
    weights = [exp (negate (e - minimumEnergy) / temperature) | e <- energies]
    partitionFunction = exp (negate minimumEnergy / temperature) * sum weights
    meanEnergy = average weights energies
    meanEnergySquared = average weights (map (^ (2 :: Int)) energies)
    meanMagnetization = average weights magnetizations
    meanMagnetizationSquared = average weights (map (^ (2 :: Int)) magnetizations)
    meanAbsoluteMagnetization = average weights (map abs magnetizations)

row :: Case -> String
row testCase =
  intercalate ","
    ( [ caseId testCase,
        show (modelSize model),
        show (length (modelBonds model)),
        show (caseTemperature testCase)
      ]
        ++ observables testCase
    )
  where
    model = caseModel testCase

main :: IO ()
main = do
  paths <- getArgs
  if null paths then error "Exact.hs requires model files" else pure ()
  cases <- mapM loadCase paths
  putStrLn "case,size,bonds,temperature,partition_function,mean_energy,mean_energy_squared,mean_magnetization,mean_magnetization_squared,mean_absolute_magnetization"
  mapM_ (putStrLn . row) cases
